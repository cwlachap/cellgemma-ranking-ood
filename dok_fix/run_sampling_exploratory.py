#!/usr/bin/env python3
"""EXPLORATORY sampling variants (PROTOCOL note 2026-12-04 17:46 EST). NOT the validated harness.
--mode dry      : validated sampler + llama.cpp DRY (sampler order dry,temperature,top_k,top_p)
--mode noreap   : validated sampler, generated in chunks; every gene token already emitted is banned
                  (logit_bias false) for the rest of the draw. Seed per chunk = seed*1000 + chunk index.
Same seed formula as run_diag.py. Appends to --out; never overwrites."""
import argparse, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())

BASE = {"temperature": 0.7, "top_k": 64, "top_p": 0.95, "min_p": 0.0, "cache_prompt": True, "stop": ["<turn|>"]}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--server", default="http://127.0.0.1:8080")
    ap.add_argument("--prompts", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--baseline", required=True); ap.add_argument("--seed-index", type=int, required=True)
    ap.add_argument("--drugs", nargs="*"); ap.add_argument("--draw-ids", nargs="*", type=int, default=[0])
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--tag", default="")
    ap.add_argument("--mode", choices=["dry", "noreap"], required=True)
    ap.add_argument("--dry-multiplier", type=float, default=2.0); ap.add_argument("--dry-base", type=float, default=1.75)
    ap.add_argument("--dry-allowed-length", type=int, default=1)
    ap.add_argument("--chunk", type=int, default=96); ap.add_argument("--max-tokens", type=int, default=8192)
    a = ap.parse_args()
    S = a.server
    print("health", urllib.request.urlopen(S + "/health", timeout=30).read().decode(), flush=True)
    sign_ids = set()
    for s in ["+", " +", "-", " -"]:
        for t in post(S + "/tokenize", {"content": s})["tokens"]:
            sign_ids.add(t if isinstance(t, int) else t["id"])
    jobs = []
    for l in Path(a.prompts).read_text(encoding="utf-8").splitlines():
        r = json.loads(l)
        if r.get("baseline") != a.baseline or r.get("concentration") != "5.0 uM": continue
        if a.drugs and r["pert_id"] not in a.drugs: continue
        for d in a.draw_ids: jobs.append((r, d))
    print(f"{len(jobs)} generations, mode={a.mode}, workers={a.workers}", flush=True)

    def one(job):
        r, d = job
        seed = 100000 * a.seed_index + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d
        t0 = time.time()
        if a.mode == "dry":
            p = dict(BASE, prompt=r["prompt"], n_predict=a.max_tokens, seed=seed,
                     samplers=["dry", "temperature", "top_k", "top_p"], dry_multiplier=a.dry_multiplier,
                     dry_base=a.dry_base, dry_allowed_length=a.dry_allowed_length, dry_penalty_last_n=16384)
            b = post(S + "/completion", p); text = b.get("content", ""); stop = b.get("stop_type")
            ntok = b.get("tokens_predicted"); chunks = 1; nban = 0
        else:
            text = ""; ntok = 0; banned = set(); stop = None; chunks = 0
            while ntok < a.max_tokens:
                n = min(a.chunk, a.max_tokens - ntok)
                p = dict(BASE, prompt=r["prompt"] + text, n_predict=n, seed=seed * 1000 + chunks,
                         samplers=["temperature", "top_k", "top_p"],
                         logit_bias=[[i, False] for i in sorted(banned)])
                b = post(S + "/completion", p); piece = b.get("content", ""); chunks += 1
                ntok += b.get("tokens_predicted") or 0; text += piece
                if piece:
                    for t in post(S + "/tokenize", {"content": piece})["tokens"]:
                        tid = t if isinstance(t, int) else t["id"]
                        if tid not in sign_ids: banned.add(tid)
                stop = b.get("stop_type")
                if stop in ("eos", "word") or b.get("stopped_eos") or b.get("stopped_word"): break
            nban = len(banned)
        el = time.time() - t0
        return {"baseline": a.baseline, "pert_id": r["pert_id"], "concentration": r["concentration"], "draw": d,
                "seed": seed, "prompt_sha": r["prompt_sha"], "content": text, "stop_type": stop, "elapsed_s": round(el, 1),
                "tokens_predicted": ntok, "tag": a.tag, "mode": a.mode, "chunks": chunks, "n_banned": nban,
                "sampling": {"dry_multiplier": a.dry_multiplier, "dry_base": a.dry_base,
                             "dry_allowed_length": a.dry_allowed_length} if a.mode == "dry" else {"chunk": a.chunk},
                "EXPLORATORY": True}

    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for k, fut in enumerate(as_completed([ex.submit(one, j) for j in jobs]), 1):
            rec = fut.result()
            with open(a.out, "a", encoding="utf-8") as fh: fh.write(json.dumps(rec) + "\n")
            sg = [t for t in rec["content"].split() if t[:1] in "+-" and len(t) > 1]
            print(f"[{k}/{len(jobs)}] {rec['baseline']} {rec['pert_id']} d{rec['draw']} {a.mode} | {rec['elapsed_s']}s | "
                  f"{rec['tokens_predicted']} tok | stop={rec['stop_type']} | signed={len(sg)} dup={len(sg)-len(set(sg))}", flush=True)

if __name__ == "__main__":
    main()
