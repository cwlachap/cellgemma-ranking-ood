#!/usr/bin/env python3
"""Exploratory DOK prelim runner. Same payload and seed formula as
dok_readiness/runner/run_two_arm_dok.py. Adds concurrent requests and an
explicit completions path. Does not modify the frozen runner.
"""
import argparse, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASELINE_ORDER = ["DOK_lenadj", "DOK_fpkm", "anchor_NCI-H596", "anchor_SW_900", "anchor_C-33_A", "LP181919_pooled",
                  "PVL196296_LesionA", "PVL196296_LesionB", "PVL196296_LesionC", "anchor_SW_900_tahoe", "DOK_lenadj_corr", "DOK_fpkm_corr", "DOK_GSE224317_counts", "LP181919_pooled_corr",
                  "PVL196296_LesionA_corr", "PVL196296_LesionB_corr", "PVL196296_LesionC_corr"]


def post(url, payload, timeout=7200):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read())


def load_done(cache):
    done = set()
    if cache.exists():
        for l in cache.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(l)
                done.add((r["baseline"], r["pert_id"], r["concentration"], r["draw"]))
            except Exception:
                pass
    return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--server", default="http://127.0.0.1:8080")
    ap.add_argument("--prompts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--draws", type=int, default=4)
    ap.add_argument("--draw-ids", nargs="*", type=int, default=None, help="specific draw indices; default 0..draws-1")
    ap.add_argument("--drugs", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--n-predict", type=int, default=8192)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()

    health = urllib.request.urlopen(a.server + "/health", timeout=30).read().decode()
    props = json.loads(urllib.request.urlopen(a.server + "/props", timeout=30).read())
    n_ctx = props.get("default_generation_settings", {}).get("n_ctx") or props.get("n_ctx")
    slots = props.get("total_slots")
    print("health", health, "n_ctx", n_ctx, "total_slots", slots, flush=True)

    cache = Path(a.out)
    cache.parent.mkdir(parents=True, exist_ok=True)
    done = load_done(cache)
    draw_ids = a.draw_ids if a.draw_ids is not None else list(range(a.draws))

    jobs = []
    for l in Path(a.prompts).read_text(encoding="utf-8").splitlines():
        r = json.loads(l)
        if r.get("baseline") != "DOK_lenadj_corr":
            continue
        if r.get("concentration") != "5.0 uM":
            continue
        if a.drugs and r["pert_id"] not in a.drugs:
            continue
        for d in draw_ids:
            if (r["baseline"], r["pert_id"], r["concentration"], d) in done:
                continue
            jobs.append((r, d))
    print(f"{len(jobs)} generations to run, workers={a.workers}", flush=True)

    def one(job):
        r, d = job
        b = r["baseline"]
        bidx = BASELINE_ORDER.index(b)
        seed = 100000 * bidx + 100 * int(r["prompt_sha"][:4], 16) % 1000 + d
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
               "predicted_per_second": tm.get("predicted_per_second"), "prompt_n": tm.get("prompt_n"),
               "truncated": body.get("truncated"), "workers": a.workers, "tag": a.tag,
               "server_slots": slots, "server_n_ctx": n_ctx}
        return rec

    t_start = time.time()
    n_ok = 0
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = [ex.submit(one, j) for j in jobs]
        for k, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            with cache.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec) + "\n")
            n_ok += 1
            tps = rec["predicted_per_second"]
            print(f"[{k}/{len(jobs)}] {rec['pert_id']} draw {rec['draw']} | {rec['elapsed_s']}s | "
                  f"{rec['tokens_predicted']} tok | {round(tps,1) if tps else None} tok/s | stop={rec['stop_type']} | "
                  f"prompt_n={rec['prompt_n']}", flush=True)
    wall = time.time() - t_start
    print("total wall s", round(wall, 1), "completed", n_ok, flush=True)


if __name__ == "__main__":
    main()
