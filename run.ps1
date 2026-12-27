$ErrorActionPreference = 'Stop'
$rtoolsBin = 'E:\R\rtools42\x86_64-w64-mingw32.static.posix\bin'
if ((Test-Path $rtoolsBin) -and ($env:PATH -notlike "*$rtoolsBin*")) {
    $env:PATH = "$rtoolsBin;$env:PATH"
}
$exe = Join-Path $PSScriptRoot 'target\release\primerMAN.exe'
if (-not (Test-Path $exe)) {
    Push-Location $PSScriptRoot
    cargo build --release
    Pop-Location
}
Start-Process -FilePath $exe
