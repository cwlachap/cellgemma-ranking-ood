#!/usr/bin/env python3
"""EXPLORATORY round 2 (PROTOCOL note 2026-12-04 18:00 EST). Validated payload except --temperature and --n-predict.
Same seed formula as run_diag.py. Appends to --out; never overwrites."""
import argparse, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())
ap = argparse.ArgumentParser()
ap.add_argument("--server", default="http://127.0.0.1:8080")
ap.add_argument("--prompts", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--baseline", required=True); ap.add_argument("--seed-index", type=int, required=True)
ap.add_argument("--drugs", nargs="*"); ap.add_argument("--draw-ids", nargs="*", type=int, default=[0])
ap.add_argument("--workers", type=int, default=1); ap.add_argument("--tag", default="")
ap.add_argument("--temperature", type=float, default=0.7); ap.add_argument("--n-predict", type=int, default=8192)
a = ap.parse_args()
print("health", urllib.request.urlopen(a.server + "/health", timeout=30).read().decode(), flush=True)
jobs = []
for l in Path(a.prompts).read_text(encoding="utf-8").splitlines():
    r = json.loads(l)
    if r.get("baseline") != a.baseline or r.get("concentration") != "5.0 uM": continue
    if a.drugs and r["pert_id"] not in a.drugs: continue
    for d in a.draw_ids: jobs.append((r, d))
print(f"{len(jobs)} generations, T={a.temperature}, n_predict={a.n_predict}, workers={a.workers}", flush=True)
def one(job):
    r, d = job
    seed = 100000 * a.seed_index + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d
    p = {"prompt": r["prompt"], "temperature": a.temperature, "top_k": 64, "top_p": 0.95, "min_p": 0.0,
         "samplers": ["temperature", "top_k", "top_p"], "n_predict": a.n_predict, "seed": seed,
         "cache_prompt": True, "stop": ["<turn|>"]}
    t0 = time.time(); b = post(a.server + "/completion", p)
    return {"baseline": a.baseline, "pert_id": r["pert_id"], "concentration": r["concentration"], "draw": d, "seed": seed,
            "prompt_sha": r["prompt_sha"], "content": b.get("content", ""), "stop_type": b.get("stop_type"),
            "tokens_predicted": b.get("tokens_predicted"), "elapsed_s": round(time.time() - t0, 1), "tag": a.tag,
            "temperature": a.temperature, "n_predict": a.n_predict, "EXPLORATORY": True}
with ThreadPoolExecutor(max_workers=a.workers) as ex:
    for k, fut in enumerate(as_completed([ex.submit(one, j) for j in jobs]), 1):
        rec = fut.result()
        with open(a.out, "a", encoding="utf-8") as fh: fh.write(json.dumps(rec) + "\n")
        sg = [t for t in rec["content"].split() if t[:1] in "+-" and len(t) > 1]
        print(f"[{k}/{len(jobs)}] {rec['baseline']} {rec['pert_id']} d{rec['draw']} {a.tag} | {rec['elapsed_s']}s | "
              f"{rec['tokens_predicted']} tok | stop={rec['stop_type']} | signed={len(sg)} dup={len(sg)-len(set(sg))}", flush=True)
