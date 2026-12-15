# Install Genomic Uniquity Pipeline on Windows: Python, Primer3, SeqKit, and BLAST.
# This install does not include GenMap.
#
#   Windows Install.bat

Write-Host "GUP Windows installer 4"
$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
[Net.ServicePointManager]::Expect100Continue = $false

$Primer3Zip = "https://github.com/primer3-org/primer3/releases/download/v2.6.1/primer3-2.6.1_exe_for_windows.zip"
$BlastTar = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz"
$SeqkitTar = "https://github.com/shenwei356/seqkit/releases/download/v2.13.0/seqkit_windows_amd64.exe.tar.gz"
$DatasetsExe = "https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/win64/datasets.exe"

function Fail([string]$Message) {
    Write-Host $Message -ForegroundColor Red
    exit 1
}

function Save-Url([string]$Url, [string]$Destination) {
    if ($Url -notmatch "^https://") {
        Fail "The download address is missing for $Destination.`n`nHow to fix it: Download the project again and double-click Windows Install."
    }
    Write-Host "Downloading $Url"
    $part = "$Destination.part"
    if (Test-Path $part) { Remove-Item -Force $part }
    $curl = Get-Command curl.exe -ErrorAction SilentlyContinue
    if ($curl) {
        & curl.exe --fail --location --retry 5 --retry-delay 3 --retry-connrefused --connect-timeout 30 -o $part $Url
        if ($LASTEXITCODE -eq 0 -and (Test-Path $part) -and ((Get-Item $part).Length -gt 0)) {
            Move-Item -Force $part $Destination
            return
        }
        if (Test-Path $part) { Remove-Item -Force $part }
        Write-Host "That download stopped. Trying again another way..."
    }
    for ($attempt = 1; $attempt -le 4; $attempt++) {
        try {
            Invoke-WebRequest -Uri $Url -OutFile $part -UseBasicParsing -TimeoutSec 900
            if ((Test-Path $part) -and ((Get-Item $part).Length -gt 0)) {
                Move-Item -Force $part $Destination
                return
            }
        } catch {
            if ($attempt -ge 4) {
                Fail "The download stopped: $Url`n`n$($_.Exception.Message)`n`nHow to fix it: Check the network connection, then double-click Windows Install again."
            }
            Write-Host "Download stopped (try $attempt of 4). Trying again..."
            Start-Sleep -Seconds (3 * $attempt)
            if (Test-Path $part) { Remove-Item -Force $part }
        }
    }
    Fail "The download stopped: $Url`n`nHow to fix it: Double-click Windows Install again. If it stops on the same file, the address for that tool is blocked or no longer exists."
}

function Expand-Tar([string]$Archive, [string]$Destination) {
    if (-not (Test-Path -LiteralPath $Archive)) {
        Fail "The downloaded file is missing: $Archive`n`nHow to fix it: Double-click Windows Install again."
    }
    if (Test-Path -LiteralPath $Destination) { Remove-Item -LiteralPath $Destination -Recurse -Force }
    New-Item -ItemType Directory -Force -Path $Destination | Out-Null
    # Windows tar treats "C:" as a computer name, so these paths stay relative.
    Push-Location -LiteralPath (Split-Path -Parent $Archive)
    try {
        & tar.exe -xf (Split-Path -Leaf $Archive) -C (Split-Path -Leaf $Destination)
        $code = $LASTEXITCODE
    } finally {
        Pop-Location
    }
    if ($code -ne 0) {
        Fail "Windows could not open $(Split-Path -Leaf $Archive).`n`nHow to fix it: Double-click Windows Install again."
    }
}

function Find-Python {
    $launcher = Get-Command py -ErrorAction SilentlyContinue
    if ($launcher) {
        foreach ($spec in @("-3.12", "-3.13", "-3.11", "-3")) {
            $path = & py $spec -c "import sys; print(sys.executable)" 2>$null
            if ($LASTEXITCODE -eq 0 -and $path) {
                return $path.Trim()
            }
        }
    }
    $candidates = @(
        "$env:LOCALAPPDATA\Programs\Python\Python312\python.exe",
        "$env:LOCALAPPDATA\Programs\Python\Python313\python.exe",
        "$env:LOCALAPPDATA\Programs\Python\Python311\python.exe"
    )
    foreach ($candidate in $candidates) {
        if (Test-Path $candidate) { return $candidate }
    }
    return $null
}

if ($env:OS -ne "Windows_NT") {
    Fail "This installer is for Windows.`n`nHow to fix it: On a Mac, double-click Mac Install."
}

$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$root = (Resolve-Path (Join-Path $here "..\..")).Path
if (-not (Test-Path (Join-Path $root "requirements.txt"))) {
    Fail "The project folder was not found.`n`nHow to fix it: Keep Windows Install.bat in the project folder, then run it again."
}
Set-Location $root

$python = Find-Python
if (-not $python) {
    $winget = Get-Command winget -ErrorAction SilentlyContinue
    if (-not $winget) {
        Fail "Python 3.11 or newer was not found, and winget is not available.`n`nHow to fix it: Install Python from https://www.python.org/downloads/ and check Add python.exe to PATH, then run this installer again."
    }
    Write-Host "Installing Python 3.12..."
    & winget install --id Python.Python.3.12 -e --scope user --accept-package-agreements --accept-source-agreements
    if ($LASTEXITCODE -ne 0) {
        Fail "Python did not install.`n`nHow to fix it: Install Python 3.12 from https://www.python.org/downloads/, then run this installer again."
    }
    $python = Find-Python
}
if (-not $python) {
    Fail "Python installed, but this window cannot see it yet.`n`nHow to fix it: Close this window, open a new one, and run the installer again."
}

Write-Host "Installing Python libraries..."
& $python -m venv (Join-Path $root ".venv")
if ($LASTEXITCODE -ne 0) {
    Fail "Python could not create the program's library folder.`n`nHow to fix it: Install Python 3.12 from python.org, then run this installer again."
}
$venvPython = Join-Path $root ".venv\Scripts\python.exe"
& $venvPython -m pip install --upgrade pip
& $venvPython -m pip install -r (Join-Path $root "requirements.txt")
if ($LASTEXITCODE -ne 0) {
    Fail "The Python libraries did not install.`n`nHow to fix it: Check the network connection, then run the installer again."
}
$site = & $venvPython -c "import site; print(site.getsitepackages()[0])"
Set-Content -Path (Join-Path $site.Trim() "gup_src.pth") -Value (Join-Path $root "src") -Encoding ascii

$tools = Join-Path $root "tools\win64"
New-Item -ItemType Directory -Force -Path $tools | Out-Null
$cache = Join-Path $env:TEMP "gup-windows-tools"
New-Item -ItemType Directory -Force -Path $cache | Out-Null

$missingTools = @()
foreach ($toolName in @("primer3_core.exe", "oligotm.exe", "ntthal.exe", "seqkit.exe", "datasets.exe", "blastn.exe")) {
    if (-not (Test-Path (Join-Path $tools $toolName))) { $missingTools += $toolName }
}
if ($missingTools.Count -eq 0) {
    Write-Host "Primer3, SeqKit, BLAST, and NCBI Datasets are already installed."
} else {
Write-Host "Installing Primer3, SeqKit, BLAST, and NCBI Datasets..."
$primerZip = Join-Path $cache "primer3.zip"
Save-Url $Primer3Zip $primerZip
$primerDir = Join-Path $cache "primer3"
if (Test-Path $primerDir) { Remove-Item -Recurse -Force $primerDir }
Expand-Archive -Path $primerZip -DestinationPath $primerDir -Force
foreach ($name in @("primer3_core.exe", "oligotm.exe", "ntthal.exe")) {
    $found = Get-ChildItem -Path $primerDir -Recurse -Filter $name | Select-Object -First 1
    if (-not $found) {
        Fail "Primer3 did not include $name.`n`nHow to fix it: Check the network connection, delete $primerZip, and run the installer again."
    }
    Copy-Item $found.FullName (Join-Path $tools $name) -Force
}

$seqkitArchive = Join-Path $cache "seqkit.tar.gz"
Save-Url $SeqkitTar $seqkitArchive
$seqkitDir = Join-Path $cache "seqkit"
Expand-Tar $seqkitArchive $seqkitDir
$seqkitFound = Get-ChildItem -Path $seqkitDir -Recurse -Filter "seqkit.exe" | Select-Object -First 1
if (-not $seqkitFound) {
    Fail "The SeqKit archive did not contain seqkit.exe.`n`nHow to fix it: Double-click Windows Install again."
}
Copy-Item $seqkitFound.FullName (Join-Path $tools "seqkit.exe") -Force

$datasets = Join-Path $tools "datasets.exe"
Save-Url $DatasetsExe $datasets

$blastArchive = Join-Path $cache "blast.tar.gz"
Save-Url $BlastTar $blastArchive
$blastDir = Join-Path $cache "blast"
Expand-Tar $blastArchive $blastDir
$blastBin = Get-ChildItem -Path $blastDir -Recurse -Directory -Filter "bin" | Select-Object -First 1
if (-not $blastBin) {
    Fail "The BLAST archive did not contain a bin folder.`n`nHow to fix it: Run the installer again."
}
Copy-Item (Join-Path $blastBin.FullName "*.exe") $tools -Force
if (-not (Test-Path (Join-Path $tools "blastn.exe"))) {
    Fail "blastn.exe was not in the BLAST archive.`n`nHow to fix it: Run the installer again."
}
}

Write-Host ("Primer3: " + (& (Join-Path $tools "primer3_core.exe") -h 2>&1 | Select-Object -First 1))
Write-Host ("SeqKit: " + (& (Join-Path $tools "seqkit.exe") version 2>&1 | Select-Object -First 1))
Write-Host ("BLAST: " + (& (Join-Path $tools "blastn.exe") -version 2>&1 | Select-Object -First 1))

& $venvPython -c @"
from pathlib import Path
from genomic_uniquity_pipeline.app.config_form import default_config, load_config, save_config
path = Path(r'$root') / 'config' / 'config.json'

def panel_ready(value) -> bool:
    if isinstance(value, dict) and value.get('accessions'):
        return True
    items = value if isinstance(value, list) else [value]
    for item in items:
        text = str(item or '').strip()
        if text and Path(text).expanduser().exists():
            return True
    return False

if path.is_file():
    current = load_config(path)
    if panel_ready(current.get('targets')) or panel_ready(current.get('neighbors')):
        raise SystemExit(0)
path.parent.mkdir(parents=True, exist_ok=True)
save_config(path, default_config())
print('Wrote a starter config with empty target and neighbor panels.')
"@
if ($LASTEXITCODE -ne 0) {
    Fail "The starter config could not be written.`n`nHow to fix it: Check that config\ can be written, then run the installer again."
}

$launcher = Join-Path $root "Genomic Uniquity Pipeline.vbs"
$wscript = Join-Path $env:SystemRoot "System32\wscript.exe"
function Add-Shortcut($LinkPath) {
    $vbsPath = Join-Path $env:TEMP "gup-shortcut.vbs"
    $vbs = @(
        'Set shell = CreateObject("WScript.Shell")'
        'Set link = shell.CreateShortcut("' + $LinkPath + '")'
        'link.TargetPath = "' + $wscript + '"'
        'link.Arguments = "//nologo ""' + $launcher + '"""'
        'link.WorkingDirectory = "' + $root + '"'
        'link.WindowStyle = 1'
        'link.Description = "Genomic Uniquity Pipeline"'
        'link.Save'
    )
    Set-Content -Path $vbsPath -Value $vbs -Encoding ASCII
    & cscript.exe /nologo $vbsPath
    if ($LASTEXITCODE -ne 0) {
        Fail "The shortcut could not be created for $LinkPath.`n`nHow to fix it: Double-click Genomic Uniquity Pipeline.vbs in the project folder."
    }
}

Write-Host "Add a shortcut to the Desktop?"
$desktopAnswer = Read-Host "Type y and press Enter for yes. Press Enter alone to skip"
if ($desktopAnswer -eq "y" -or $desktopAnswer -eq "Y") {
    $desktop = [Environment]::GetFolderPath("Desktop")
    Add-Shortcut (Join-Path $desktop "Genomic Uniquity Pipeline.lnk")
    Write-Host "Desktop shortcut: Genomic Uniquity Pipeline"
}
$startMenu = Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs"
Add-Shortcut (Join-Path $startMenu "Genomic Uniquity Pipeline.lnk")
Write-Host "Start menu: Genomic Uniquity Pipeline"

Write-Host "Open Genomic Uniquity Pipeline now?"
$openAnswer = Read-Host "Type y and press Enter for yes. Press Enter alone to skip"
if ($openAnswer -eq "y" -or $openAnswer -eq "Y") {
    Start-Process -FilePath $wscript -ArgumentList "//nologo `"$launcher`"" -WorkingDirectory $root
}

Write-Host "Install finished. Open Genomic Uniquity Pipeline from the Start menu."
Write-Host "Primer3, SeqKit, and BLAST are in tools\win64."
Write-Host "GenMap does not work on Windows. This install does not include it, and a Windows run will not score mappability."
