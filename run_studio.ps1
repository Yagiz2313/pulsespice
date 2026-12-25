param(
    [int]$Port = 8765,
    [string]$BindHost = "127.0.0.1"
)
$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
if (-not (Test-Path "$root\build\pulsespice.exe")) {
    & "$root\build.ps1"
}
$env:PYTHONPATH = "$root\python"
Write-Host "Launching PulseSPICE Studio at http://${BindHost}:${Port}" -ForegroundColor Green
python -m pulsespice.server --host $BindHost --port $Port
