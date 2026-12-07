"""A13 token-id parity (uncalibrated SW 900): llama-server /tokenize vs HF tokenizer on the exact prompts."""
import json, os, sys, urllib.request, hashlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_hf_check_a13 import load_prompts, ROOT, REPO
from transformers import AutoTokenizer, GenerationConfig
M = os.path.expanduser('~/.cache/huggingface/hub/models--google--cellgemma-e4b/snapshots/6212145e0131d3744171739ea5232afc6aaa7c76')
tok = AutoTokenizer.from_pretrained(M)
gc = GenerationConfig.from_pretrained(M)
def post(path, body):
    r = urllib.request.Request('http://127.0.0.1:8081' + path, data=json.dumps(body).encode(), headers={'Content-Type': 'application/json'})
    return json.loads(urllib.request.urlopen(r, timeout=120).read())
# llama.cpp n_prompt_tokens recorded in completions (prompt_n is only the uncached part; record max over draws)
comp = {'two_arm/prompts/prompts_anchor_SW_900.jsonl': 'two_arm/results/sw900_truth/completions.jsonl'}
out = dict(special=dict(bos=[tok.bos_token, tok.bos_token_id], eos=[tok.eos_token, tok.eos_token_id],
                        eot=['<turn|>', tok.convert_tokens_to_ids('<turn|>')], pad=[tok.pad_token, tok.pad_token_id],
                        generation_config_eos=gc.eos_token_id), prompts=[])
ok = True
for p in load_prompts():
    hf = tok('<bos>' + p['prompt'], add_special_tokens=False)['input_ids']
    ll_add = post('/tokenize', {'content': p['prompt'], 'add_special': True, 'parse_special': True})['tokens']   # what /completion does
    ll_bos = post('/tokenize', {'content': '<bos>' + p['prompt'], 'add_special': False, 'parse_special': True})['tokens']
    pn = [int(json.loads(l)['prompt_n']) for l in (ROOT / 'sw900_truth_completions.jsonl')  # copy of two_arm/results/sw900_truth/completions.jsonl from the box (not present on AUICope)
          .read_text(encoding='utf-8').splitlines()
          if json.loads(l)['prompt_sha'] == p['prompt_sha']]
    same = hf == ll_add == ll_bos
    ok &= same and hf[0] == tok.bos_token_id and hf.count(tok.bos_token_id) == 1
    rec = dict(label=p['label'], prompt_sha=p['prompt_sha'], n_hf=len(hf), n_llama_add_special=len(ll_add), n_llama_bos_literal=len(ll_bos),
               identical=same, llama_completion_prompt_n_values=sorted(set(pn)), first_ids=hf[:8], last_ids=hf[-8:],
               ids_sha256=hashlib.sha256(json.dumps(hf).encode()).hexdigest(), hf_ids=hf, llama_ids=ll_add)
    if not same:
        i = next((k for k, (x, y) in enumerate(zip(hf, ll_add)) if x != y), min(len(hf), len(ll_add)))
        rec['first_mismatch'] = i
    out['prompts'].append(rec)
    print(p['label'], 'HF', len(hf), 'llama', len(ll_add), len(ll_bos), 'identical' if same else 'MISMATCH', 'completion prompt_n', sorted(set(pn)), flush=True)
out['all_identical'] = ok
(ROOT / 'token_parity.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print('ALL_IDENTICAL' if ok else 'PARITY_FAIL', json.dumps(out['special']))
