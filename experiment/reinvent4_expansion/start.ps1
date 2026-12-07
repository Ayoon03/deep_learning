$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..\..')).Path
$taskPython = 'C:\Python314\python.exe'
$taskScript = Join-Path $PSScriptRoot 'run_pipeline.py'
$taskStamp = Get-Date -Format 'yyyyMMdd-HHmmss'
$taskOut = Join-Path $PSScriptRoot "logs\pipeline-$taskStamp.out.log"
$taskErr = Join-Path $PSScriptRoot "logs\pipeline-$taskStamp.err.log"
$taskProcess = Start-Process -FilePath $taskPython -ArgumentList ('"' + $taskScript + '"') -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskOut -RedirectStandardError $taskErr -PassThru
[pscustomobject]@{pid=$taskProcess.Id; stdout=$taskOut; stderr=$taskErr; progress=(Join-Path $PSScriptRoot 'progress.json')} | ConvertTo-Json
