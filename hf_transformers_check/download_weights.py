import time, sys
from huggingface_hub import snapshot_download
t=time.time()
p=snapshot_download("google/cellgemma-e4b", revision="6212145e0131d3744171739ea5232afc6aaa7c76",
  allow_patterns=["*.json","*.safetensors","README.md"], ignore_patterns=["decoders/*","controls_sample.json","kg_sentences.json"])
print("DONE", p, round(time.time()-t), "s", flush=True)
