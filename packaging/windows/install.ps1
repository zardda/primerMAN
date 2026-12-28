param(
    [switch]$Silent
)

$ErrorActionPreference = 'Stop'

$appName = 'primerMAN'
$appVersion = '0.4.3'
$publisher = 'zardda'
$sourceDir = $PSScriptRoot
$installDir = Join-Path $env:LOCALAPPDATA "Programs\$appName"
$startMenuDir = Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs\$appName"
$desktopDir = [Environment]::GetFolderPath('Desktop')
$uninstallKey = "HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\$appName"

# Create install directory and copy payload
New-Item -ItemType Directory -Force -Path $installDir | Out-Null

$filesToCopy = @('primerMAN.exe', 'primerman-cli.exe', 'LICENSE', 'THIRD_PARTY_NOTICES.md', 'THIRD_PARTY_LICENSES.txt', 'README.md', 'config.json.example')
foreach ($file in $filesToCopy) {
    $src = Join-Path $sourceDir $file
    if (Test-Path $src) {
        Copy-Item -Force -Path $src -Destination (Join-Path $installDir $file)
    }
}

$dataDir = Join-Path $installDir 'data'
New-Item -ItemType Directory -Force -Path $dataDir | Out-Null
foreach ($dataFile in @('genome.fa.gz', 'ann.gff3.gz', 'README.md')) {
    $src = if ($dataFile -eq 'README.md') { Join-Path $sourceDir 'data_README.md' } else { Join-Path $sourceDir $dataFile }
    if (Test-Path $src) {
        Copy-Item -Force -Path $src -Destination (Join-Path $dataDir $dataFile)
    }
}

$exePath = Join-Path $installDir 'primerMAN.exe'
if (-not (Test-Path $exePath)) {
    throw "Installation failed: $exePath was not copied."
}

# Create Start Menu & Desktop shortcuts
$wsh = New-Object -ComObject WScript.Shell
New-Item -ItemType Directory -Force -Path $startMenuDir | Out-Null

$startShortcut = $wsh.CreateShortcut((Join-Path $startMenuDir "$appName.lnk"))
$startShortcut.TargetPath = $exePath
$startShortcut.WorkingDirectory = $installDir
$startShortcut.Description = 'primerMAN - Primer design and sequence analysis suite'
$startShortcut.IconLocation = "$exePath,0"
$startShortcut.Save()

if ($desktopDir -and (Test-Path $desktopDir)) {
    $desktopShortcut = $wsh.CreateShortcut((Join-Path $desktopDir "$appName.lnk"))
    $desktopShortcut.TargetPath = $exePath
    $desktopShortcut.WorkingDirectory = $installDir
    $desktopShortcut.Description = 'primerMAN - Primer design and sequence analysis suite'
    $desktopShortcut.IconLocation = "$exePath,0"
    $desktopShortcut.Save()
}

# Write uninstaller scripts
$uninstallPs1 = @'
param(
    [switch]$Silent
)
$ErrorActionPreference = 'SilentlyContinue'
$appName = 'primerMAN'
$installDir = $PSScriptRoot
$startMenuDir = Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs\$appName"
$desktopLink = Join-Path ([Environment]::GetFolderPath('Desktop')) "$appName.lnk"
$uninstallKey = "HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\$appName"

Get-Process -Name 'primerMAN' -ErrorAction SilentlyContinue | Stop-Process -Force

if (Test-Path $desktopLink) { Remove-Item -Force $desktopLink }
if (Test-Path $startMenuDir) { Remove-Item -Recurse -Force $startMenuDir }
if (Test-Path $uninstallKey) { Remove-Item -Recurse -Force $uninstallKey }

if (-not $Silent) {
    Add-Type -AssemblyName System.Windows.Forms
    [System.Windows.Forms.MessageBox]::Show(
        "primerMAN has been uninstalled.",
        "primerMAN Uninstall",
        [System.Windows.Forms.MessageBoxButtons]::OK,
        [System.Windows.Forms.MessageBoxIcon]::Information
    ) | Out-Null
}

# Schedule deletion of install directory after this script exits
Start-Process -WindowStyle Hidden -FilePath 'cmd.exe' -ArgumentList "/c ping 127.0.0.1 -n 3 > nul & rmdir /s /q `"$installDir`""
'@

Set-Content -Path (Join-Path $installDir 'uninstall.ps1') -Value $uninstallPs1 -Encoding UTF8

$uninstallCmd = "@echo off`r`npowershell.exe -NoProfile -ExecutionPolicy Bypass -File `"%~dp0uninstall.ps1`"`r`n"
Set-Content -Path (Join-Path $installDir 'uninstall.cmd') -Value $uninstallCmd -Encoding ASCII

# Register in Add/Remove Programs (HKCU, no admin required)
$uninstallCmdPath = Join-Path $installDir 'uninstall.cmd'
$sizeKb = [int]((Get-ChildItem -Path $installDir -File | Measure-Object -Property Length -Sum).Sum / 1024)
New-Item -Path $uninstallKey -Force | Out-Null
Set-ItemProperty -Path $uninstallKey -Name 'DisplayName' -Value $appName
Set-ItemProperty -Path $uninstallKey -Name 'DisplayVersion' -Value $appVersion
Set-ItemProperty -Path $uninstallKey -Name 'Publisher' -Value $publisher
Set-ItemProperty -Path $uninstallKey -Name 'InstallLocation' -Value $installDir
Set-ItemProperty -Path $uninstallKey -Name 'DisplayIcon' -Value "$exePath,0"
Set-ItemProperty -Path $uninstallKey -Name 'UninstallString' -Value "`"$uninstallCmdPath`""
Set-ItemProperty -Path $uninstallKey -Name 'NoModify' -Value 1 -Type DWord
Set-ItemProperty -Path $uninstallKey -Name 'NoRepair' -Value 1 -Type DWord
Set-ItemProperty -Path $uninstallKey -Name 'EstimatedSize' -Value $sizeKb -Type DWord

if (-not $Silent) {
    Add-Type -AssemblyName System.Windows.Forms
    $result = [System.Windows.Forms.MessageBox]::Show(
        "primerMAN v$appVersion has been installed to:`n$installDir`n`nStart Menu and Desktop shortcuts have been created.`nLaunch primerMAN now?",
        "primerMAN Setup Complete",
        [System.Windows.Forms.MessageBoxButtons]::YesNo,
        [System.Windows.Forms.MessageBoxIcon]::Information
    )
    if ($result -eq [System.Windows.Forms.DialogResult]::Yes) {
        Start-Process -FilePath $exePath -WorkingDirectory $installDir
    }
}
