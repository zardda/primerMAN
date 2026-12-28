$ErrorActionPreference = 'Stop'

$scriptDir = $PSScriptRoot
$repoRoot = (Resolve-Path (Join-Path $scriptDir '..\..')).Path
$releaseExe = Join-Path $repoRoot 'target\release\primerMAN.exe'
$releaseCliExe = Join-Path $repoRoot 'target\release\primerman-cli.exe'
$distDir = Join-Path $repoRoot 'dist'
$stagingDir = Join-Path $scriptDir 'staging'
$outputExe = Join-Path $distDir 'primerMAN-0.4.2-windows-x64-setup.exe'
$sedPath = Join-Path $scriptDir 'primerMAN.SED'
$iexpress = Join-Path $env:WINDIR 'System32\iexpress.exe'

if (-not (Test-Path $iexpress)) {
    throw "iexpress.exe not found at $iexpress"
}
if (-not (Test-Path $releaseExe)) {
    throw "Release binary not found at $releaseExe. Run 'cargo build --release' first."
}
if (-not (Test-Path $releaseCliExe)) {
    throw "Release CLI binary not found at $releaseCliExe. Run 'cargo build --release --bin primerMAN --bin primerman-cli' first."
}

New-Item -ItemType Directory -Force -Path $distDir | Out-Null
if (Test-Path $stagingDir) {
    Remove-Item -Recurse -Force $stagingDir
}
New-Item -ItemType Directory -Force -Path $stagingDir | Out-Null

Copy-Item -Force $releaseExe (Join-Path $stagingDir 'primerMAN.exe')
Copy-Item -Force $releaseCliExe (Join-Path $stagingDir 'primerman-cli.exe')
Copy-Item -Force (Join-Path $repoRoot 'LICENSE') (Join-Path $stagingDir 'LICENSE')
Copy-Item -Force (Join-Path $repoRoot 'THIRD_PARTY_NOTICES.md') (Join-Path $stagingDir 'THIRD_PARTY_NOTICES.md')
Copy-Item -Force (Join-Path $repoRoot 'THIRD_PARTY_LICENSES.txt') (Join-Path $stagingDir 'THIRD_PARTY_LICENSES.txt')
Copy-Item -Force (Join-Path $repoRoot 'README.md') (Join-Path $stagingDir 'README.md')
Copy-Item -Force (Join-Path $repoRoot 'config.json.example') (Join-Path $stagingDir 'config.json.example')
Copy-Item -Force (Join-Path $repoRoot 'data\genome.fa.gz') (Join-Path $stagingDir 'genome.fa.gz')
Copy-Item -Force (Join-Path $repoRoot 'data\ann.gff3.gz') (Join-Path $stagingDir 'ann.gff3.gz')
Copy-Item -Force (Join-Path $repoRoot 'data\README.md') (Join-Path $stagingDir 'data_README.md')
Copy-Item -Force (Join-Path $scriptDir 'install.ps1') (Join-Path $stagingDir 'install.ps1')
Copy-Item -Force (Join-Path $scriptDir 'install.cmd') (Join-Path $stagingDir 'install.cmd')

$sedContent = @"
[Version]
Class=IEXPRESS
SEDVersion=3
[Options]
PackagePurpose=InstallApp
ShowInstallProgramWindow=1
HideExtractAnimation=0
UseLongFileName=1
InsideCompressed=0
CAB_FixedSize=0
CAB_ResvCodeSigning=0
RebootMode=N
InstallPrompt=%InstallPrompt%
DisplayLicense=%DisplayLicense%
FinishMessage=%FinishMessage%
TargetName=%TargetName%
FriendlyName=%FriendlyName%
AppLaunched=%AppLaunched%
PostInstallCmd=%PostInstallCmd%
AdminQuietInstCmd=%AdminQuietInstCmd%
UserQuietInstCmd=%UserQuietInstCmd%
SourceFiles=SourceFiles
[Strings]
InstallPrompt=Install primerMAN v0.4.2 to your computer?
DisplayLicense=
FinishMessage=
TargetName=$outputExe
FriendlyName=primerMAN v0.4.2 Setup
AppLaunched=cmd /c install.cmd
PostInstallCmd=<None>
AdminQuietInstCmd=cmd /c install.cmd -Silent
UserQuietInstCmd=cmd /c install.cmd -Silent
FILE0="primerMAN.exe"
FILE1="LICENSE"
FILE2="THIRD_PARTY_NOTICES.md"
FILE3="THIRD_PARTY_LICENSES.txt"
FILE4="README.md"
FILE5="config.json.example"
FILE6="genome.fa.gz"
FILE7="ann.gff3.gz"
FILE8="data_README.md"
FILE9="install.ps1"
FILE10="install.cmd"
FILE11="primerman-cli.exe"
[SourceFiles]
SourceFiles0=$stagingDir\
[SourceFiles0]
%FILE0%=
%FILE1%=
%FILE2%=
%FILE3%=
%FILE4%=
%FILE5%=
%FILE6%=
%FILE7%=
%FILE8%=
%FILE9%=
%FILE10%=
%FILE11%=
"@

# IExpress requires ASCII/ANSI encoding with Windows CRLF line endings
$sedContentCrlf = ($sedContent -replace "`r?`n", "`r`n").TrimEnd("`r`n") + "`r`n"
[System.IO.File]::WriteAllText($sedPath, $sedContentCrlf, [System.Text.Encoding]::ASCII)

if (Test-Path $outputExe) {
    Remove-Item -Force $outputExe
}

$proc = Start-Process -FilePath $iexpress -ArgumentList @('/N', '/Q', $sedPath) -Wait -PassThru
if ($proc.ExitCode -ne 0) {
    throw "iexpress.exe exited with code $($proc.ExitCode)"
}

# Clean up temporary staging and SED directive
if (Test-Path $stagingDir) {
    Remove-Item -Recurse -Force $stagingDir
}
if (Test-Path $sedPath) {
    Remove-Item -Force $sedPath
}

if (-not (Test-Path $outputExe)) {
    throw "Expected installer not produced at $outputExe"
}

$item = Get-Item $outputExe
$bytes = [System.IO.File]::ReadAllBytes($outputExe)
if ($bytes.Length -lt 2 -or $bytes[0] -ne 0x4D -or $bytes[1] -ne 0x5A) {
    throw "Output file does not have a valid PE MZ header!"
}
Write-Output ("BUILT_OK: {0} ({1:N0} bytes)" -f $item.FullName, $item.Length)
