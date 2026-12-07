#!/usr/bin/env python3
"""Oral-identity diagnostic runner (copy of dok_fix/run_diag.py; only change: all baselines in one pool, draw-major order).
Diagnostic runner for rebuilt baselines. Same payload/sampler as dok_prelim/run_prelim_parallel.py.
Differences: takes any baseline id, no baseline filter, explicit seed, appends to a NEW completions file.
Seed = 100000 * seed_index + 100 * int(prompt_sha[:4],16) % 1000 + draw (same formula; new ids get new indices >= 17).
"""
import argparse, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--server", default="http://127.0.0.1:8080")
    ap.add_argument("--prompts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--baseline", default=None)
    ap.add_argument("--seed-index", type=int, required=True)
    ap.add_argument("--drugs", nargs="*", default=None)
    ap.add_argument("--draw-ids", nargs="*", type=int, default=[0])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--tag", default="")
    ap.add_argument("--concentration", default=None, help="If set, keep only this concentration string")
    a = ap.parse_args()
    health = urllib.request.urlopen(a.server + "/health", timeout=30).read().decode()
    props = json.loads(urllib.request.urlopen(a.server + "/props", timeout=30).read())
    n_ctx = props.get("default_generation_settings", {}).get("n_ctx") or props.get("n_ctx")
    slots = props.get("total_slots")
    print("health", health, "n_ctx", n_ctx, "total_slots", slots, flush=True)
    cache = Path(a.out); cache.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if cache.exists():
        for l in cache.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(l); done.add((r["baseline"], r["pert_id"], r["concentration"], r["draw"], r.get("tag")))
            except Exception:
                pass
    jobs = []
    for l in Path(a.prompts).read_text(encoding="utf-8").splitlines():
        r = json.loads(l)
        if a.baseline and r.get("baseline") != a.baseline:
            continue
        if getattr(a, "concentration", None) and r.get("concentration") != a.concentration:
            continue
        if a.drugs and r["pert_id"] not in a.drugs:
            continue
        for d in a.draw_ids:
            if (r["baseline"], r["pert_id"], r["concentration"], d, a.tag) in done:
                continue
            jobs.append((r, d))
    jobs.sort(key=lambda j: j[1])
    print(f"{len(jobs)} generations to run, workers={a.workers}", flush=True)

    def one(job):
        r, d = job
        seed = 100000 * a.seed_index + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d
        payload = {"prompt": r["prompt"], "temperature": 0.7, "top_k": 64, "top_p": 0.95, "min_p": 0.0,
                   "samplers": ["temperature", "top_k", "top_p"], "n_predict": 8192, "seed": seed,
                   "cache_prompt": True, "stop": ["<turn|>"]}
        t0 = time.time()
        body = post(a.server + "/completion", payload)
        el = time.time() - t0
        tm = body.get("timings") or {}
        return {"baseline": r["baseline"], "pert_id": r["pert_id"], "concentration": r["concentration"], "draw": d, "seed": seed,
                "prompt_sha": r["prompt_sha"], "content": body.get("content", ""), "stop_type": body.get("stop_type"),
                "elapsed_s": round(el, 1), "tokens_predicted": body.get("tokens_predicted", tm.get("predicted_n")),
                "predicted_per_second": tm.get("predicted_per_second"), "prompt_n": tm.get("prompt_n"),
                "truncated": body.get("truncated"), "workers": a.workers, "tag": a.tag,
                "server_slots": slots, "server_n_ctx": n_ctx, "stopping_word": body.get("stopping_word"),
                "stopped_eos": body.get("stopped_eos"), "stopped_limit": body.get("stopped_limit")}

    t_start = time.time(); n_ok = 0
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = [ex.submit(one, j) for j in jobs]
        for k, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            with cache.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec) + "\n")
            n_ok += 1
            sg = [t for t in rec["content"].split() if t[:1] in "+-" and len(t) > 1]
            print(f"[{k}/{len(jobs)}] {rec['baseline']} {rec['pert_id']} draw {rec['draw']} | {rec['elapsed_s']}s | "
                  f"{rec['tokens_predicted']} tok | stop={rec['stop_type']} | signed={len(sg)} dup={len(sg)-len(set(sg))}", flush=True)
    print("total wall s", round(time.time() - t_start, 1), "completed", n_ok, flush=True)

if __name__ == "__main__":
    main()
