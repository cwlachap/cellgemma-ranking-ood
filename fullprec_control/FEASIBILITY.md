# A11 BF16 feasibility (2026-12-05 America/New_York)

- GPU: RTX 4070 Ti SUPER 16376 MiB
- BF16 GGUF: 14.415 GB at fullprec_control/models/cellgemma-e4b-BF16.gguf
- Load: llama-server -c 16384 -ngl 99 --parallel 1 → ~10565 MiB VRAM, health ok
- Throughput: ~56 tok/s (probe_throughput.py)
- Prior Q8_0-only server stopped for this swap; port 8080 was idle
