#!/usr/bin/env python3
"""Run the pre-built two-arm CellGemma prompts against a local llama-server.

Standard library only (urllib). Works on Windows (python) and Linux.
Resumable: every completion is appended to results/completions.jsonl and skipped on rerun.

Usage:
  python src/run_two_arm.py --draws 8                  # full design
  python src/run_two_arm.py --draws 1 --baselines DOK_lenadj anchor_NCI-H596 --drugs Celecoxib   # smoke
Sampler = official card settings used by the existing pipeline (temp 0.7, top_k 64, top_p 0.95, min_p 0).
"""
import argparse, json, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROMPTS = ROOT / "prompts"  # this folder's prompts/ (corrected DOK + patient prompts)
RESULTS = ROOT / "results"; RESULTS.mkdir(exist_ok=True)
CACHE = RESULTS / "completions.jsonl"
BASELINE_ORDER = ["DOK_lenadj", "DOK_fpkm", "anchor_NCI-H596", "anchor_SW_900", "anchor_C-33_A", "LP181919_pooled",
                  "PVL196296_LesionA", "PVL196296_LesionB", "PVL196296_LesionC", "anchor_SW_900_tahoe", "DOK_lenadj_corr", "DOK_fpkm_corr", "DOK_GSE224317_counts", "LP181919_pooled_corr",
                  "PVL196296_LesionA_corr", "PVL196296_LesionB_corr", "PVL196296_LesionC_corr"]
DEFAULT_BASELINES = ["DOK_lenadj_corr", "LP181919_pooled_corr",
                     "PVL196296_LesionA_corr", "PVL196296_LesionB_corr", "PVL196296_LesionC_corr"]

def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())

def load_done():
    done = set()
    if CACHE.exists():
        for l in CACHE.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(l); done.add((r["baseline"], r["pert_id"], r["concentration"], r["draw"]))
            except Exception:
                pass
    return done

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--server", default="http://127.0.0.1:8080")
    ap.add_argument("--draws", type=int, default=8)
    ap.add_argument("--baselines", nargs="*", default=DEFAULT_BASELINES)
    ap.add_argument("--drugs", nargs="*", default=None, help="restrict to these drug ids")
    ap.add_argument("--doses", nargs="*", default=["5.0 uM"], help="default only 5.0 uM; add '0.5 uM' '0.05 uM' for dose arm")
    ap.add_argument("--n-predict", type=int, default=8192)
    ap.add_argument("--out", default=None, help="separate completions file (default results/completions.jsonl)")
    ap.add_argument("--seed-index", type=int, default=None, help="baseline index used for the seed of baselines not in BASELINE_ORDER")
    a = ap.parse_args()
    global CACHE
    if a.out: CACHE = Path(a.out)
    # health / context check
    urllib.request.urlopen(a.server + "/health", timeout=30).read()
    props = json.loads(urllib.request.urlopen(a.server + "/props", timeout=30).read())
    n_ctx = props.get("default_generation_settings", {}).get("n_ctx") or props.get("n_ctx")
    print("server ok, n_ctx =", n_ctx)
    if n_ctx and n_ctx < 16384:
        raise SystemExit("n_ctx < 16384: restart llama-server with -c 16384")
    done = load_done()
    jobs = []
    for b in a.baselines:
        for l in (PROMPTS / f"prompts_{b}.jsonl").read_text(encoding="utf-8").splitlines():
            r = json.loads(l)
            if a.drugs and r["pert_id"] not in a.drugs: continue
            if r["concentration"] not in a.doses: continue
            for d in range(a.draws):
                if (b, r["pert_id"], r["concentration"], d) in done: continue
                jobs.append((b, r, d))
    print(f"{len(jobs)} generations to run")
    t_start = time.time()
    for k, (b, r, d) in enumerate(jobs, 1):
        bidx = BASELINE_ORDER.index(b) if b in BASELINE_ORDER else a.seed_index
        seed = 100000 * bidx + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d  # deterministic; recorded
        payload = {"prompt": r["prompt"], "temperature": 0.7, "top_k": 64, "top_p": 0.95, "min_p": 0.0,
                   "samplers": ["temperature", "top_k", "top_p"], "n_predict": a.n_predict, "seed": seed,
                   "cache_prompt": True, "stop": ["<turn|>"]}
        t0 = time.time()
        body = post(a.server + "/completion", payload)
        el = time.time() - t0
        tm = body.get("timings") or {}
        rec = {"baseline": b, "pert_id": r["pert_id"], "concentration": r["concentration"], "draw": d, "seed": seed,
               "prompt_sha": r["prompt_sha"], "content": body.get("content", ""), "stop_type": body.get("stop_type"),
               "elapsed_s": round(el, 1), "tokens_predicted": body.get("tokens_predicted", tm.get("predicted_n")),
               "predicted_per_second": tm.get("predicted_per_second"), "prompt_n": tm.get("prompt_n")}
        with CACHE.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"[{k}/{len(jobs)}] {b} | {r['pert_id']} {r['concentration']} | draw {d} | {el:.0f}s | "
              f"{rec['tokens_predicted']} tok | {rec['predicted_per_second'] and round(rec['predicted_per_second'],1)} tok/s | stop={rec['stop_type']}", flush=True)
    print("total wall s", round(time.time() - t_start, 1))

if __name__ == "__main__":
    main()
