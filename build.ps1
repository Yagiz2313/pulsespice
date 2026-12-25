$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
Write-Host "Configuring & building PulseSPICE C++14 Engine..." -ForegroundColor Cyan
cmake -S $root -B "$root\build" -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build "$root\build" --parallel
Write-Host "Running C++ unit tests..." -ForegroundColor Cyan
& "$root\build\pulsespice_tests.exe"
Write-Host "Build complete: $root\build\pulsespice.exe" -ForegroundColor Green
