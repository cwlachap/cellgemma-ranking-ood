@echo off
cd /d C:\Users\lacha\cellgemma-two-arm\hf_transformers_check_a13
set PYTHONIOENCODING=utf-8
set PYTHONUNBUFFERED=1
"C:\Users\lacha\cellgemma-two-arm\hf_transformers_check\.venv\Scripts\python.exe" run_hf_check_a13.py --n 10 >> "C:\Users\lacha\cellgemma-two-arm\hf_transformers_check_a13\stdout.log" 2>> "C:\Users\lacha\cellgemma-two-arm\hf_transformers_check_a13\stderr.log"
