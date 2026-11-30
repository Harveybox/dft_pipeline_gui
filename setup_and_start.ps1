param(
    [string]$PythonExe = "",
    [switch]$CheckRuntimeOnly
)

$ErrorActionPreference = "Stop"
$repoRoot = $PSScriptRoot
$venvPython = Join-Path $repoRoot ".venv\Scripts\python.exe"

function Stop-WithMessage([string]$Message) {
    Write-Host "`n$Message" -ForegroundColor Red
    exit 1
}

function Test-PythonRuntime($Candidate) {
    # Windows PowerShell treats native stderr as an ErrorRecord. A missing
    # py -3.11 must not abort discovery of an installed 3.12 or PATH Python.
    $previousPreference = $ErrorActionPreference
    try {
        $ErrorActionPreference = "Continue"
        $prefix = $Candidate.Prefix
        $probe = 'import sys, tkinter, venv; assert sys.version_info >= (3, 10); print(sys.executable)'
        $output = @(& $Candidate.Executable @prefix -c $probe 2>&1)
        $code = $LASTEXITCODE
        if ($code -eq 0 -and $output.Count -gt 0) {
            $runtime = "$($output[-1])".Trim()
            if (Test-Path -LiteralPath $runtime -PathType Leaf) { return $runtime }
        }
    }
    catch { }
    finally { $ErrorActionPreference = $previousPreference }
    return $null
}

try {
    if ($PythonExe) {
        $PythonExe = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($PythonExe)
    }
    Set-Location $repoRoot

    $runtime = $null
    if (Test-Path $venvPython) {
        $runtime = Test-PythonRuntime @{ Executable = $venvPython; Prefix = @() }
        if (-not $runtime) {
            Stop-WithMessage "The local .venv is not usable on this computer. Rename the .venv folder (for example to .venv_old), then run again. Do not copy a virtual environment from another computer."
        }
    }
    else {
        $candidates = @()
        if ($PythonExe) {
            $candidates += @{ Executable = $PythonExe; Prefix = @() }
        }
        if ($env:DFT_PYTHON_EXE) {
            $candidates += @{ Executable = $env:DFT_PYTHON_EXE; Prefix = @() }
        }
        $pythonCommand = Get-Command python.exe -ErrorAction SilentlyContinue
        if ($pythonCommand) {
            $candidates += @{ Executable = $pythonCommand.Source; Prefix = @() }
        }
        $pyLauncher = Get-Command py.exe -ErrorAction SilentlyContinue
        if ($pyLauncher) {
            foreach ($version in @("-3.11", "-3.12", "-3.10", "-3")) {
                $candidates += @{ Executable = $pyLauncher.Source; Prefix = @($version) }
            }
        }
        foreach ($base in @($env:LOCALAPPDATA, $env:ProgramFiles, ${env:ProgramFiles(x86)})) {
            if (-not $base) { continue }
            foreach ($pattern in @("Programs\Python\Python*\python.exe", "Python*\python.exe")) {
                foreach ($item in Get-ChildItem -Path (Join-Path $base $pattern) -ErrorAction SilentlyContinue) {
                    $candidates += @{ Executable = $item.FullName; Prefix = @() }
                }
            }
        }
        foreach ($distribution in @("anaconda3", "miniconda3")) {
            if ($env:USERPROFILE) {
                $candidates += @{ Executable = (Join-Path $env:USERPROFILE "$distribution\python.exe"); Prefix = @() }
            }
        }

        foreach ($candidate in $candidates) {
            if (-not (Test-Path -LiteralPath $candidate.Executable -PathType Leaf)) { continue }
            $runtime = Test-PythonRuntime $candidate
            if ($runtime) { break }
        }

        if (-not $runtime) {
            Stop-WithMessage 'No usable Python runtime found. Install 64-bit Python 3.11 or 3.12 from https://www.python.org/downloads/windows/ (including Tcl/Tk and pip), then run again. Or pass -PythonExe "C:\path\to\python.exe".'
        }

        Write-Host "Using Python: $runtime"
        if ($CheckRuntimeOnly) { exit 0 }
        Write-Host "Creating the local virtual environment..."
        & $runtime -m venv (Join-Path $repoRoot ".venv")
        if ($LASTEXITCODE -ne 0) { Stop-WithMessage "Could not create the virtual environment." }
    }
    if ($CheckRuntimeOnly) { Write-Host "Using Python: $runtime"; exit 0 }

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
