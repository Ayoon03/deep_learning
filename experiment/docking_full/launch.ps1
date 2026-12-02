$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskPython = Join-Path (Split-Path $taskRoot -Parent) 'admet_ai\.venv\Scripts\python.exe'
$taskScript = Join-Path $taskRoot 'run_pipeline.py'
$taskStamp = Get-Date -Format 'yyyyMMdd-HHmmss'
$taskLog = Join-Path $taskRoot ('logs\full-' + $taskStamp + '.log')
$taskErrorLog = Join-Path $taskRoot ('logs\full-' + $taskStamp + '.stderr.log')
$taskArguments = '"' + $taskScript + '"'
$taskProcess = Start-Process -FilePath $taskPython -ArgumentList $taskArguments -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskLog -RedirectStandardError $taskErrorLog -PassThru
@{pid=$taskProcess.Id;log=$taskLog;stderr=$taskErrorLog;started=(Get-Date).ToUniversalTime().ToString('o')} | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $taskRoot 'launch.json') -Encoding UTF8
Write-Output ('Started PID ' + $taskProcess.Id + ': ' + $taskLog)
