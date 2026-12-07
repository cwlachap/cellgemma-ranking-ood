# CGP-21 status: powershell -ExecutionPolicy Bypass -File C:\Users\lacha\cellgemma-two-arm\hf_transformers_check\status.ps1
$d = Split-Path -Parent $MyInvocation.MyCommand.Path
$p = Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -match 'run_hf_check' }
"runner: " + $(if ($p) { "RUNNING (pid " + (($p | ForEach-Object ProcessId) -join ',') + ")" } else { "not running" })
$rows = @(); if (Test-Path "$d\results.jsonl") { $rows = @(Get-Content "$d\results.jsonl" | Where-Object { $_.Trim() } | ForEach-Object { $_ | ConvertFrom-Json }) }
"draws done: $($rows.Count) / 40"
$rows | Group-Object source | ForEach-Object { "{0,-34} n={1,2}  eos={2}  limit={3}  missed={4}  other={5}" -f $_.Name, $_.Count, @($_.Group | Where-Object stop -eq 'eos').Count, @($_.Group | Where-Object stop -eq 'limit').Count, @($_.Group | Where-Object stop -eq 'harness_missed_stop').Count, @($_.Group | Where-Object stop -eq 'other').Count }
"last log lines:"; Get-Content "$d\run.log" | Where-Object { $_ -notmatch 'Loading weights' } | Select-Object -Last 4

