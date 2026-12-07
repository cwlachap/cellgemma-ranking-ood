#!/usr/bin/env python3
"""Reproduction check: card example (5 sampled + 1 greedy) and dose-spelling test (Gefitinib, Afatinib, U+1D707 mu).
Uses the existing llama-server at 127.0.0.1:8080 (galinilin/cellgemma-e4b-GGUF Q8_0). Writes only new files."""
import json, time, os, sys, hashlib, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__))
SERVER = "http://127.0.0.1:8080"
OUT = os.path.join(HERE, "reproduction_completions.jsonl")
LOG = os.path.join(HERE, "reproduction_log.txt")

def log(msg):
    line = time.strftime("%H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")

def complete(prompt, seed, greedy=False):
    if greedy:
        payload = {"prompt": prompt, "temperature": 0.0, "top_k": 1, "n_predict": 8192, "seed": seed,
                   "cache_prompt": True, "stop": ["<turn|>"]}
    else:
        payload = {"prompt": prompt, "temperature": 0.7, "top_k": 64, "top_p": 0.95, "min_p": 0.0,
                   "samplers": ["temperature", "top_k", "top_p"], "n_predict": 8192, "seed": seed,
                   "cache_prompt": True, "stop": ["<turn|>"]}
    req = urllib.request.Request(SERVER + "/completion", data=json.dumps(payload).encode("utf-8"),
                                 headers={"Content-Type": "application/json; charset=utf-8"})
    t0 = time.time()
    body = json.loads(urllib.request.urlopen(req, timeout=3600).read().decode("utf-8"))
    return body, payload, time.time() - t0

jobs = []
card_prompt = open(os.path.join(HERE, "card_example_prompt.txt"), encoding="utf-8").read()
for d in range(5):
    jobs.append(dict(task="card_example", label="Panobinostat_0.5uM_tahoe_cell0", draw=d, seed=700000 + d, greedy=False, prompt=card_prompt))
jobs.append(dict(task="card_example", label="Panobinostat_0.5uM_tahoe_cell0", draw="greedy", seed=700000, greedy=True, prompt=card_prompt))
for l in open(os.path.join(HERE, "dose_mu_prompts.jsonl"), encoding="utf-8"):
    r = json.loads(l)
    base = 900300 if r["pert_id"] == "Gefitinib" else 900600
    for d in range(4):
        jobs.append(dict(task="dose_mu", label=r["pert_id"], draw=d, seed=base + d, greedy=False, prompt=r["prompt"],
                         baseline=r["baseline"], concentration=r["concentration"]))

done = set()
if os.path.exists(OUT):
    for l in open(OUT, encoding="utf-8"):
        x = json.loads(l); done.add((x["task"], x["label"], str(x["draw"])))
log(f"jobs: {len(jobs)}, already done: {len(done)}")
for j in jobs:
    key = (j["task"], j["label"], str(j["draw"]))
    if key in done:
        continue
    body, payload, dt = complete(j["prompt"], j["seed"], j["greedy"])
    rec = {k: v for k, v in j.items() if k != "prompt"}
    rec.update({"prompt_sha256": hashlib.sha256(j["prompt"].encode("utf-8")).hexdigest(),
                "sampling": {k: v for k, v in payload.items() if k not in ("prompt",)},
                "content": body.get("content", ""), "stop_type": body.get("stop_type"),
                "tokens_predicted": body.get("tokens_predicted"), "tokens_evaluated": body.get("tokens_evaluated"),
                "elapsed_s": round(dt, 1), "timings": body.get("timings")})
    with open(OUT, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    tps = (body.get("timings") or {}).get("predicted_per_second")
    log(f"{j['task']} | {j['label']} | draw {j['draw']} | seed {j['seed']} | {dt:.1f}s | {body.get('tokens_predicted')} tok | "
        f"{round(tps,1) if tps else None} tok/s | stop={body.get('stop_type')}")
log("ALL DONE")
