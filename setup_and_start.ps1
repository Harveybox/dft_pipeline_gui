$ErrorActionPreference = "Stop"
$repoRoot = $PSScriptRoot
$venvPython = Join-Path $repoRoot ".venv\Scripts\python.exe"

function Stop-WithMessage([string]$Message) {
    Write-Host "`n$Message" -ForegroundColor Red
    Read-Host "Press Enter to close"
    exit 1
}

try {
    Set-Location $repoRoot

    if (-not (Test-Path $venvPython)) {
        $candidates = @()
        $pyLauncher = Get-Command py.exe -ErrorAction SilentlyContinue
        if ($pyLauncher) {
            foreach ($version in @("-3.11", "-3.12", "-3.10", "-3")) {
                $candidates += @{ Executable = $pyLauncher.Source; Prefix = @($version) }
            }
        }
        $pythonCommand = Get-Command python.exe -ErrorAction SilentlyContinue
        if ($pythonCommand) {
            $candidates += @{ Executable = $pythonCommand.Source; Prefix = @() }
        }

        $selected = $null
        foreach ($candidate in $candidates) {
            $prefix = $candidate.Prefix
            $versionOutput = & $candidate.Executable @prefix --version 2>&1
            if ($LASTEXITCODE -eq 0 -and "$versionOutput" -match "Python (\d+)\.(\d+)") {
                if ([int]$Matches[1] -gt 3 -or ([int]$Matches[1] -eq 3 -and [int]$Matches[2] -ge 10)) {
                    $selected = $candidate
                    break
                }
            }
        }

        if (-not $selected) {
            Stop-WithMessage "Python 3.10 or newer is required. Install Python from https://www.python.org/downloads/windows/ and enable the Python launcher, then run this file again."
        }

        Write-Host "Creating the local virtual environment..."
        $prefix = $selected.Prefix
        & $selected.Executable @prefix -m venv (Join-Path $repoRoot ".venv")
        if ($LASTEXITCODE -ne 0) { Stop-WithMessage "Could not create the virtual environment." }
    }

    $requirementsPath = Join-Path $repoRoot "requirements.txt"
    $requirementsHash = (Get-FileHash $requirementsPath -Algorithm SHA256).Hash
    $installedHashPath = Join-Path $repoRoot ".venv\.requirements.sha256"
    $installedHash = if (Test-Path $installedHashPath) { (Get-Content $installedHashPath -Raw).Trim() } else { "" }
    if ($installedHash -ne $requirementsHash) {
        Write-Host "Installing desktop dependencies..."
        & $venvPython -m pip install --upgrade pip
        if ($LASTEXITCODE -ne 0) { Stop-WithMessage "Could not update pip. Check your network connection and try again." }
        & $venvPython -m pip install -r $requirementsPath
        if ($LASTEXITCODE -ne 0) { Stop-WithMessage "Dependency installation failed. Check the Python version and network connection." }
        Set-Content -Path $installedHashPath -Value $requirementsHash -NoNewline
    }

    $configPath = Join-Path $repoRoot "config.json"
    if (-not (Test-Path $configPath)) {
        Copy-Item (Join-Path $repoRoot "config.example.json") $configPath
    }

    Write-Host "Starting the DFT Pipeline GUI..."
    & $venvPython (Join-Path $repoRoot "dft_gui.py") @args
    exit $LASTEXITCODE
}
catch {
    Stop-WithMessage $_.Exception.Message
}
