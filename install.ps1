# chemsmith-installer v2
param(
    [string]$DshHome = "",
    [string]$PythonExe = "",
    [string]$VenvDir = "",
    [switch]$SkipPip
)

$ErrorActionPreference = "Stop"
if (Get-Variable -Name PSNativeCommandUseErrorActionPreference -ErrorAction SilentlyContinue) {
    $PSNativeCommandUseErrorActionPreference = $false
}
$RepoRoot = $PSScriptRoot

function Invoke-Native {
    param(
        [string]$Exe,
        [string[]]$ArgList,
        [switch]$Quiet,
        [string]$FailMessage = ""
    )
    $prevEap = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try {
        if ($Quiet) {
            $null = & $Exe @ArgList 2>&1
        } else {
            & $Exe @ArgList
        }
        $script:LastNativeExit = [int]$LASTEXITCODE
    } finally {
        $ErrorActionPreference = $prevEap
    }
    if ($FailMessage -and ($script:LastNativeExit -ne 0)) {
        throw "$FailMessage (exit code $script:LastNativeExit)"
    }
}

function Join-Segments {
    param(
        [string]$Base,
        [string[]]$Parts
    )
    $cur = $Base
    foreach ($p in $Parts) {
        $cur = Join-Path $cur $p
    }
    return $cur
}

if (-not $DshHome) {
    if ($env:DSH_HOME) {
        $DshHome = $env:DSH_HOME
    } else {
        $userHome = if ($HOME) { $HOME } else { $env:USERPROFILE }
        $DshHome = Join-Path $userHome ".dsh"
    }
}

function Test-PythonCandidate {
    param(
        [string]$Exe,
        [string[]]$PrefixArgs = @()
    )
    if (-not $Exe) { return $null }
    $prevEap = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try {
        $cmd = Get-Command $Exe -ErrorAction SilentlyContinue
        $resolved = if ($cmd) { $cmd.Source } elseif (Test-Path $Exe) { (Resolve-Path $Exe).Path } else { $null }
        if (-not $resolved) { return $null }
        $probeArgs = @()
        if ($PrefixArgs) { $probeArgs += $PrefixArgs }
        $probeArgs += @("-c", "import sys, venv, ensurepip; print(sys.executable); raise SystemExit(0 if sys.version_info >= (3, 10) else 1)")
        $out = & $resolved @probeArgs 2>$null
        if ($LASTEXITCODE -eq 0 -and $out) {
            return ($out | Select-Object -Last 1).Trim()
        }
    } catch {
        return $null
    } finally {
        $ErrorActionPreference = $prevEap
    }
    return $null
}

$BasePy = $null
if ($PythonExe) {
    $BasePy = Test-PythonCandidate -Exe $PythonExe
} else {
    $candidates = @(
        @{ Exe = "python"; Args = @() },
        @{ Exe = "python3"; Args = @() },
        @{ Exe = "py"; Args = @("-3") },
        @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "python.exe")); Args = @() },
        @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "bin", "python3")); Args = @() },
        @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "python")); Args = @() }
    )
    $runtimeRoot = Join-Path $DshHome "dsh-runtimes"
    if (Test-Path $runtimeRoot) {
        Get-ChildItem -Path $runtimeRoot -Directory -ErrorAction SilentlyContinue | ForEach-Object {
            $candidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "python.exe")); Args = @() }
            $candidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "bin", "python3")); Args = @() }
            $candidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "python")); Args = @() }
        }
    }
    foreach ($c in $candidates) {
        $BasePy = Test-PythonCandidate -Exe $c.Exe -PrefixArgs $c.Args
        if ($BasePy) { break }
    }
}

if (-not $BasePy) {
    [Console]::Error.WriteLine("Python 3.10+ (with venv & pip) was not found. Please install Python 3.11+ from https://www.python.org/downloads/ (check 'Add Python to PATH') or open DSH Desktop once to download its runtime.")
    exit 1
}
Write-Output "[chemsmith] Using Python: $BasePy"

$HelperSrc = Join-Segments $RepoRoot @("scripts", "dsh_install_helper.py")
$prevEapProf = $ErrorActionPreference
$ErrorActionPreference = "Continue"
try {
    $ProfileLines = & $BasePy -X utf8 $HelperSrc resolve-profiles --dsh-home $DshHome 2>$null
    $ProfExit = [int]$LASTEXITCODE
} finally {
    $ErrorActionPreference = $prevEapProf
}
if ($ProfExit -ne 0) {
    [Console]::Error.WriteLine("Failed to locate an initialized DSH profile under $DshHome. Launch DSH Desktop once first.")
    exit 1
}
$ProfileDirs = @($ProfileLines | ForEach-Object { $_.Trim() } | Where-Object { $_ })
if ($ProfileDirs.Count -eq 0) {
    [Console]::Error.WriteLine("No DSH profile directories found under $DshHome.")
    exit 1
}
Write-Output ("[chemsmith] Target DSH profile(s): " + ($ProfileDirs -join "; "))

$InstallRoot = Join-Path $DshHome "chemsmith"
New-Item -ItemType Directory -Force -Path $InstallRoot | Out-Null

$RuntimePy = $BasePy
if (-not $SkipPip) {
    $TargetVenv = if ($VenvDir) { $VenvDir } else { Join-Path $InstallRoot "venv" }
    $VenvWinPy = Join-Segments $TargetVenv @("Scripts", "python.exe")
    $VenvPosixPy = Join-Segments $TargetVenv @("bin", "python")
    $VenvPy = if (Test-Path $VenvPosixPy) { $VenvPosixPy } else { $VenvWinPy }
    if (-not (Test-Path $VenvPy)) {
        Write-Output "[chemsmith] Creating virtual environment at $TargetVenv ..."
        Invoke-Native -Exe $BasePy -ArgList @("-m", "venv", $TargetVenv) -FailMessage "venv creation failed"
        $VenvPy = if (Test-Path $VenvPosixPy) { $VenvPosixPy } else { $VenvWinPy }
    }
    $RuntimePy = (Resolve-Path $VenvPy).Path

    Push-Location $RepoRoot
    try {
        Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", $HelperSrc, "pip-install", "--python", $RuntimePy, "--repo-root", $RepoRoot, "--wall-timeout", "180")
        if ($script:LastNativeExit -ne 0) {
            [Console]::Error.WriteLine(
                "[chemsmith] pip installation failed across all mirrors (exit code $script:LastNativeExit).`n" +
                "Troubleshooting:`n" +
                "  1. Check internet/DNS connectivity or disable global TUN VPN mode.`n" +
                "  2. Re-run install.ps1 after fixing network access (the venv at $TargetVenv is reused idempotently).`n" +
                "  3. Optionally set PIP_INDEX_URL to a custom PyPI mirror before re-running."
            )
            exit 1
        }
    } finally {
        Pop-Location
    }
}

$SkillDir = Join-Segments $DshHome @("skills", "chemsmith")
New-Item -ItemType Directory -Force -Path $SkillDir | Out-Null
Copy-Item -Force (Join-Path $RepoRoot "SKILL.md") (Join-Path $SkillDir "SKILL.md")
Copy-Item -Force (Join-Path $RepoRoot "AI_SETUP.md") (Join-Path $SkillDir "AI_SETUP.md")

$ExoBridgeSrc = Join-Segments $RepoRoot @("dsh-bundle", "chemsmith-exoskeleton.mjs")
$ExoRoot = Join-Path $DshHome "workbench-v2"
if ((Test-Path -Path $ExoRoot -PathType Container) -and (Test-Path -Path $ExoBridgeSrc -PathType Leaf)) {
    $ExoPartsDir = Join-Path $ExoRoot "parts"
    New-Item -ItemType Directory -Force -Path $ExoPartsDir | Out-Null
    Copy-Item -Force $ExoBridgeSrc (Join-Path $ExoPartsDir "chemsmith.mjs")
    Write-Output "[chemsmith] Installed workbench-v2 bridge at: $(Join-Path $ExoPartsDir 'chemsmith.mjs')"
}

$ExamplesDst = Join-Path $InstallRoot "examples"
if (Test-Path (Join-Path $RepoRoot "examples")) {
    New-Item -ItemType Directory -Force -Path $ExamplesDst | Out-Null
    Copy-Item -Force -Recurse (Join-Segments $RepoRoot @("examples", "*")) $ExamplesDst
}
Copy-Item -Force $HelperSrc (Join-Path $InstallRoot "dsh_install_helper.py")
Copy-Item -Force (Join-Path $RepoRoot "uninstall.ps1") (Join-Path $InstallRoot "uninstall.ps1")
Copy-Item -Force (Join-Path $RepoRoot "uninstall.sh") (Join-Path $InstallRoot "uninstall.sh")

$RegArgs = @("-X", "utf8", (Join-Path $InstallRoot "dsh_install_helper.py"), "register", "--python", $RuntimePy)
foreach ($pd in $ProfileDirs) {
    $RegArgs += @("--profile-dir", $pd)
}
Invoke-Native -Exe $RuntimePy -ArgList $RegArgs -FailMessage "Failed to update cordis.patch.yml"

$prevPyPath = $env:PYTHONPATH
try {
    if ($SkipPip) {
        $srcDir = Join-Path $RepoRoot "src"
        $pathSep = [System.IO.Path]::PathSeparator
        $env:PYTHONPATH = if ($prevPyPath) { "$srcDir$pathSep$prevPyPath" } else { $srcDir }
    }
    Write-Output "[chemsmith] Running self-tests (packs & mcp --selftest)..."
    Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "chemsmith", "packs") -FailMessage "chemsmith packs failed"
    Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "chemsmith", "mcp", "--selftest") -FailMessage "chemsmith mcp --selftest failed"
} finally {
    $env:PYTHONPATH = $prevPyPath
}

Write-Output ""
Write-Output "[chemsmith] Installation completed successfully!"
Write-Output "[chemsmith] Skill installed at: $(Join-Path $SkillDir 'SKILL.md')"
Write-Output "[chemsmith] IMPORTANT: Please completely close and reopen DeepSeek Harness (DSH) Desktop once to activate ChemSmith."
Write-Output "[chemsmith] To uninstall later, run: $(Join-Path $InstallRoot 'uninstall.ps1')"
