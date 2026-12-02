param([ValidateSet('benchmark','full')][string]$Mode = 'benchmark')
$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskPython = Join-Path (Split-Path $taskRoot -Parent) 'admet_ai\.venv\Scripts\python.exe'
$taskScript = Join-Path $taskRoot 'run_full.py'
if ($Mode -eq 'full') { $taskScript = Join-Path $taskRoot 'run_pipeline.py' }
$taskArguments = '"' + $taskScript + '"'
$taskStamp = Get-Date -Format 'yyyyMMdd-HHmmss'
$taskLog = Join-Path $taskRoot ('logs\' + $Mode + '-' + $taskStamp + '.log')
$taskErrorLog = Join-Path $taskRoot ('logs\' + $Mode + '-' + $taskStamp + '.stderr.log')
$taskProcess = Start-Process -FilePath $taskPython -ArgumentList $taskArguments -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskLog -RedirectStandardError $taskErrorLog -PassThru
@{pid=$taskProcess.Id;mode=$Mode;log=$taskLog;stderr=$taskErrorLog;started=(Get-Date).ToUniversalTime().ToString('o')} | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $taskRoot 'launch.json') -Encoding UTF8
Write-Output ('Started PID ' + $taskProcess.Id + ': ' + $taskLog)
