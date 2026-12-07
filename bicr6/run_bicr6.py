#!/usr/bin/env python3
"""BICR6 L1000 arm (Amendment 7), copied from a6_panel/run_a6_panel.py; only changes: seed index 11, --tier filter, defaults.
Original docstring: Amendment 6 confirmatory panel (A6.3): SW 900 + Hs 766T Tahoe-control baselines, 14 drugs, 5.0 uM, 32 draws.
Validated sampler, unchanged: temperature 0.7, top_k 64, top_p 0.95, min_p 0.0, samplers temperature->top_k->top_p,
n_predict 8192, stop <turn|>, cache_prompt. Seed formula identical to two_arm/src/run_two_arm.py:
seed = 100000*baseline_index + 100*int(prompt_sha[:4],16) % 1000 + draw; anchor_SW_900_tahoe index 9 (as in the
existing 4-draw set), Hs_766T_tahoe_k20_v2 index 10. Jobs ordered draw-major so any stop leaves complete draw prefixes.
Resumable: appends to --out and skips (baseline, drug, conc, draw) already present. 4 parallel slots (validated
equivalent to single-slot in the 17:12 exploratory note)."""
import argparse, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
SEED_INDEX = {"anchor_SW_900_tahoe": 9, "Hs_766T_tahoe_k20_v2": 10, "BICR6_l1000_level3": 11}
def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())
ap = argparse.ArgumentParser()
ap.add_argument("--server", default="http://127.0.0.1:8080")
ap.add_argument("--prompts", default="prompts_bicr6.jsonl"); ap.add_argument("--out", default="completions_bicr6.jsonl"); ap.add_argument("--tier", default="primary")
ap.add_argument("--draws", type=int, default=32); ap.add_argument("--workers", type=int, default=4)
a = ap.parse_args()
print("health", urllib.request.urlopen(a.server + "/health", timeout=30).read().decode(), flush=True)
done = set()
if Path(a.out).exists():
    for l in Path(a.out).read_text(encoding="utf-8").splitlines():
        try: r = json.loads(l); done.add((r["baseline"], r["pert_id"], r["concentration"], r["draw"]))
        except Exception: pass
P = [r for r in (json.loads(l) for l in Path(a.prompts).read_text(encoding="utf-8").splitlines()) if a.tier == "all" or r["tier"] == a.tier]
jobs = [(r, d) for d in range(a.draws) for r in P if (r["baseline"], r["pert_id"], r["concentration"], d) not in done]
print(f"{len(jobs)} generations to run ({len(done)} already done)", flush=True)
def one(job):
    r, d = job
    seed = 100000 * SEED_INDEX[r["baseline"]] + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d
    p = {"prompt": r["prompt"], "temperature": 0.7, "top_k": 64, "top_p": 0.95, "min_p": 0.0,
         "samplers": ["temperature", "top_k", "top_p"], "n_predict": 8192, "seed": seed, "cache_prompt": True, "stop": ["<turn|>"]}
    t0 = time.time(); b = post(a.server + "/completion", p); tm = b.get("timings") or {}
    return {"baseline": r["baseline"], "pert_id": r["pert_id"], "concentration": r["concentration"], "draw": d, "seed": seed,
            "prompt_sha": r["prompt_sha"], "content": b.get("content", ""), "stop_type": b.get("stop_type"),
            "tokens_predicted": b.get("tokens_predicted", tm.get("predicted_n")), "predicted_per_second": tm.get("predicted_per_second"),
            "prompt_n": tm.get("prompt_n"), "elapsed_s": round(time.time() - t0, 1)}
t_start = time.time()
with ThreadPoolExecutor(max_workers=a.workers) as ex:
    futs = [ex.submit(one, j) for j in jobs]
    for k, fut in enumerate(as_completed(futs), 1):
        rec = fut.result()
        with open(a.out, "a", encoding="utf-8") as fh: fh.write(json.dumps(rec) + "\n")
        print(f"[{k}/{len(jobs)}] {rec['baseline']} | {rec['pert_id']} | draw {rec['draw']} | {rec['elapsed_s']}s | "
              f"{rec['tokens_predicted']} tok | stop={rec['stop_type']} | wall {time.time()-t_start:.0f}s", flush=True)
print("total wall s", round(time.time() - t_start, 1), flush=True)
