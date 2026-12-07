"""CGP-21: Hugging Face transformers termination spot-check for CellGemma e4b.

Same prompts as the llama.cpp runs (selected by prompt_sha = sha256(prompt)[:16]),
wrapped exactly as the model card's generate(): "<bos>" + prompt, where the stored
prompt already is "<|turn>user\n{body}<turn|>\n<|turn>model\n"; tokenized with
add_special_tokens=False; do_sample=True, temperature=0.7, max_new_tokens=8192,
eos_token_id=[tokenizer.eos_token_id, id('<turn|>')] (card); top_k/top_p inherited
from the repo generation_config (64 / 0.95, identical to the llama.cpp runs).

Placement: BF16. All weights on the GPU except the per-layer-input embedding table
(model.embed_tokens_per_layer, ~6 GB), which stays in CPU RAM; only its looked-up
rows are copied to the GPU each step (an exact lookup, no numerical change).
Fallback --placement auto uses device_map='auto' + max_memory (accelerate offload).
Appends one JSON line per draw to results.jsonl (resumable).
"""
import argparse, hashlib, json, os, platform, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
SOURCES = [  # label, file, baseline, prompt_sha, llama.cpp reference
    ("a1_tissue_TS_tongue_basal", "oral_identity_test/prompts_oral_identity.jsonl", "TS_tongue_basal", "a7a339b18970ec9a",
     "E1 tissue Source; llama.cpp Q8_0 Rapamycin: 3/3 capped (limit)"),
    ("a2_tissue_gingiva_keratinocyte", "oral_identity_test/prompts_oral_identity.jsonl", "gingiva_keratinocyte_normal", "825fbd14884b040d",
     "E1 tissue Source (oral); llama.cpp Q8_0 Rapamycin: 3/3 capped (limit)"),
    ("b_SW900_DepMap_tahoecal", "dok_fix/prompts_anchor_SW_900_depmap_tahoecal_8drug_5uM.jsonl", "anchor_SW_900_depmap_tahoecal", "641586f03d1312f5",
     "D3 Tahoe-calibrated DepMap SW 900; llama.cpp Q8_0 Rapamycin: 12/12 EOS (24/24 panel)"),
    ("c_SW900_Tahoe", "oral_identity_test/prompts_oral_identity.jsonl", "SW900_tahoe", "b9a54a8a554aa2f0",
     "in-distribution Tahoe DMSO SW 900 (same E1 batch); llama.cpp Q8_0 Rapamycin: 3/3 EOS"),
]
DRUG = "Rapamycin"

def metrics(content):  # identical to paper/scripts/build_master_draws.py
    toks = content.split()
    sg = [t for t in toks if t[:1] in '+-' and len(t) > 1]
    genes = [t[1:] for t in sg]
    return len(sg), len(set(genes)), len(sg) - len(set(genes)), len(sg) - len(set(sg))

def log(msg):
    line = time.strftime('%Y-%m-%d %H:%M:%S') + ' ' + msg
    print(line, flush=True)
    with open(ROOT / 'run.log', 'a', encoding='utf-8') as f:
        f.write(line + '\n')

def load_prompts():
    out = []
    for label, rel, bl, sha, ref in SOURCES:
        hit = None
        for l in (REPO / rel).read_text(encoding='utf-8').splitlines():
            r = json.loads(l)
            if r['baseline'] == bl and r['pert_id'] == DRUG and r['concentration'] == '5.0 uM':
                hit = r; break
        assert hit is not None, (rel, bl)
        h = hashlib.sha256(hit['prompt'].encode()).hexdigest()[:16]
        assert h == sha == hit['prompt_sha'], (label, h, sha)
        assert hit['prompt'].startswith('<|turn>user\n') and hit['prompt'].endswith('Target: <turn|>\n<|turn>model\n')
        out.append(dict(label=label, file=rel, baseline=bl, prompt_sha=sha, llama_ref=ref, prompt=hit['prompt']))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=10, help='draws per Source')
    ap.add_argument('--model', default=os.path.expanduser('~/.cache/huggingface/hub/models--google--cellgemma-e4b/snapshots/6212145e0131d3744171739ea5232afc6aaa7c76'))
    ap.add_argument('--revision', default='6212145e0131d3744171739ea5232afc6aaa7c76')
    ap.add_argument('--placement', choices=['split', 'auto'], default='split')
    ap.add_argument('--max-new', type=int, default=8192)
    ap.add_argument('--out', default=str(ROOT / 'results.jsonl'))
    ap.add_argument('--max-time', type=float, default=3600.0, help='per-draw wall-clock safety cap (s); hit => stop=other')
    a = ap.parse_args()

    import torch, transformers, accelerate
    from transformers import AutoModelForCausalLM, AutoTokenizer
    prompts = load_prompts()
    vers = dict(python=sys.version.split()[0], torch=torch.__version__, cuda=torch.version.cuda, transformers=transformers.__version__,
                accelerate=accelerate.__version__, gpu=torch.cuda.get_device_name(0), platform=platform.platform(),
                model_id='google/cellgemma-e4b', model_revision=a.revision, placement=a.placement)
    log('START ' + json.dumps(vers))
    tok = AutoTokenizer.from_pretrained(a.model)
    from transformers import GenerationConfig
    eot = tok.convert_tokens_to_ids('<turn|>')
    eos_tok = tok.convert_tokens_to_ids('<eos>')
    assert eos_tok == tok.eos_token_id, (eos_tok, tok.eos_token_id)
    gce = GenerationConfig.from_pretrained(a.model).eos_token_id
    gce = gce if isinstance(gce, list) else [gce]
    eos_ids = sorted(set([tok.eos_token_id, eot] + list(gce)))
    eos_strs = {i: tok.convert_ids_to_tokens(i) for i in eos_ids}
    log(f'stop ids resolved: {eos_strs} (tokenizer.eos={tok.eos_token_id}, <turn|>={eot}, generation_config.eos={gce})')
    t0 = time.time()
    if a.placement == 'auto':
        model = AutoModelForCausalLM.from_pretrained(a.model, dtype=torch.bfloat16, device_map='auto',
                                                     max_memory={0: '13GiB', 'cpu': '24GiB'}).eval()
        dev = model.device
    else:
        from accelerate.hooks import remove_hook_from_module
        pname = 'model.embed_tokens_per_layer'
        model = AutoModelForCausalLM.from_pretrained(a.model, dtype=torch.bfloat16,
                                                     device_map={pname: 'cpu', 'model.embed_tokens': 0, 'model.layers': 0, 'model.norm': 0,
                                                                 'model.rotary_emb': 0, 'model.per_layer_model_projection': 0,
                                                                 'model.per_layer_projection_norm': 0, 'lm_head': 0}).eval()
        pmod = model.get_submodule(pname)
        remove_hook_from_module(pmod, recurse=True)  # keep the table resident in CPU RAM (no per-step weight streaming)
        devs = {str(x.device) for x in pmod.parameters()} | {str(x.device) for x in pmod.buffers()}
        assert devs == {'cpu'}, devs
        others = {str(x.device) for n, x in model.named_parameters() if not n.startswith(pname)}
        log(f'param devices: {pname}={devs}; others={others}')
        orig = pmod.forward
        def fwd(input_ids, *args, **kw):
            return orig(input_ids.to('cpu'), *args, **kw).to('cuda:0', non_blocking=False)
        pmod.forward = fwd
        dev = torch.device('cuda:0')
        log(f'split placement: {pname} kept on CPU ({sum(p.numel() for p in pmod.parameters())/1e9:.2f} B params); rest on cuda:0')
    log(f'model loaded in {time.time()-t0:.0f}s; cuda alloc {torch.cuda.memory_allocated()/2**30:.2f} GiB; eos_ids={eos_ids}; '
        f'gen_config top_k={model.generation_config.top_k} top_p={model.generation_config.top_p}')

    jobs = [(d, p) for d in range(a.n) for p in prompts]  # interleaved a1,a2,b,c,a1,a2,b,c,...
    seed_of = lambda p, d: 21_000_000 + 1000 * (int(p['prompt_sha'][:4], 16) % 100) + d
    placement_map = ({k: str(v) for k, v in getattr(model, 'hf_device_map', {}).items()} if a.placement == 'auto' else
                     {'model.embed_tokens_per_layer': 'cpu (resident; accelerate hook removed; row lookup on CPU, result copied to cuda:0)',
                      'all other modules (embed_tokens/lm_head tied, 42 layers, norms, per_layer_model_projection)': 'cuda:0'})
    manifest = dict(task='CGP-21', created=time.strftime('%Y-%m-%dT%H:%M:%S%z'), versions=vers, model_path=a.model,
                    placement_map=placement_map, cuda_alloc_gib_after_load=round(torch.cuda.memory_allocated()/2**30, 2),
                    max_new_tokens=a.max_new, per_draw_max_time_s=a.max_time, stop_ids=eos_strs,
                    sampler=dict(do_sample=True, temperature=0.7, top_k=model.generation_config.top_k, top_p=model.generation_config.top_p,
                                 note='top_k/top_p inherited from repo generation_config; card generate() sets only do_sample/temperature'),
                    prompt_wrapping="'<bos>' + stored prompt ('<|turn>user\\n{body}<turn|>\\n<|turn>model\\n'); add_special_tokens=False (card)",
                    sources=[{k: v for k, v in p.items() if k != 'prompt'} for p in prompts], drug=DRUG, draws_per_source=a.n,
                    order='interleaved by draw index', seeds=[dict(source=p['label'], draw=d, seed=seed_of(p, d)) for d, p in jobs],
                    seeding='torch.manual_seed(seed) + torch.cuda.manual_seed_all(seed) immediately before each generate()')
    mp = Path(a.out).with_name(Path(a.out).stem + '_manifest.json')
    mp.write_text(json.dumps(manifest, indent=1), encoding='utf-8')
    log(f'manifest written: {mp}')
    done = set()
    outp = Path(a.out)
    if outp.exists():
        for l in outp.read_text(encoding='utf-8').splitlines():
            if l.strip():
                r = json.loads(l); done.add((r['source'], r['draw']))
    for d, p in jobs:
        if (p['label'], d) in done:
            continue
        seed = seed_of(p, d)
        text = '<bos>' + p['prompt']
        enc = tok(text, return_tensors='pt', add_special_tokens=False).to(dev)
        n_in = enc['input_ids'].shape[1]
        torch.manual_seed(seed); torch.cuda.manual_seed_all(seed)
        torch.cuda.synchronize(); t1 = time.time()
        with torch.no_grad():
            out = model.generate(**enc, max_new_tokens=a.max_new, do_sample=True, temperature=0.7,
                                 pad_token_id=tok.pad_token_id, eos_token_id=eos_ids, max_time=a.max_time)
        torch.cuda.synchronize(); el = time.time() - t1
        gen = out[0, n_in:].tolist()
        last = gen[-1] if gen else None
        stopped = last in eos_ids
        n_gen = len(gen)
        content = tok.decode(gen, skip_special_tokens=True).strip()
        raw = tok.decode(gen, skip_special_tokens=False)
        str_pos = {s: raw.find(s) for s in ('<turn|>', '<eos>')}
        id_pos = {eos_strs[i]: (gen.index(i) if i in gen else -1) for i in eos_ids}
        has_stop = any(v >= 0 for v in str_pos.values()) or any(v >= 0 for v in id_pos.values())
        if stopped:
            stop = 'eos'
        elif has_stop:
            stop = 'harness_missed_stop'
        elif n_gen >= a.max_new:
            stop = 'limit'
        else:
            stop = 'other'
        sg, uq, dg, ds = metrics(content)
        rec = dict(source=p['label'], baseline=p['baseline'], pert_id=DRUG, concentration='5.0 uM', draw=d, seed=seed,
                   prompt_sha=p['prompt_sha'], prompt_file=p['file'], n_prompt_tokens=n_in, n_generated=n_gen,
                   stop=stop, stop_token_id=last if stopped else None,
                   stop_string_first_char_pos=str_pos, stop_id_first_token_pos=id_pos, raw_with_special=raw,
                   stop_token=tok.convert_ids_to_tokens(last) if stopped else None,
                   n_eot_in_output=gen.count(eot), n_eos_in_output=gen.count(tok.eos_token_id),
                   n_stop_ids_in_output={eos_strs[i]: gen.count(i) for i in eos_ids},
                   wall_s=round(el, 1), tok_per_s=round(n_gen / el, 2), signed=sg, unique_genes=uq, dup_gene=dg, dup_signed=ds,
                   llama_ref=p['llama_ref'], content=content, versions=vers,
                   sampler=dict(do_sample=True, temperature=0.7, top_k=model.generation_config.top_k,
                                top_p=model.generation_config.top_p, max_new_tokens=a.max_new, eos_token_id=eos_ids),
                   finished_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
        with open(outp, 'a', encoding='utf-8') as f:
            f.write(json.dumps(rec) + '\n')
        log(f"{p['label']} draw {d}: {rec['stop']} tok={n_gen} last_id={last} wall={el:.0f}s ({rec['tok_per_s']} tok/s) signed={sg} unique={uq} dup={dg}")
    log('ALL DONE')

if __name__ == '__main__':
    main()
