param([Parameter(Mandatory=$true)][string]$Payload)
$ErrorActionPreference = 'Stop'
$taskData = Get-Content -LiteralPath $Payload -Raw -Encoding UTF8 | ConvertFrom-Json
$taskPopup = New-Object -ComObject WScript.Shell
$null = $taskPopup.Popup([string]$taskData.message, [int]$taskData.seconds, [string]$taskData.title, 64)
