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
        @{ Exe = (Join-Path $DshHome "dsh-runtimes\dsh-primary-runtime\dependencies\python\python.exe"); Args = @() }
    )
    $runtimeRoot = Join-Path $DshHome "dsh-runtimes"
    if (Test-Path $runtimeRoot) {
        Get-ChildItem -Path $runtimeRoot -Directory -ErrorAction SilentlyContinue | ForEach-Object {
            $candidates += @{ Exe = (Join-Path $_.FullName "dependencies\python\python.exe"); Args = @() }
        }
    }
    foreach ($c in $candidates) {
        $BasePy = Test-PythonCandidate -Exe $c.Exe -PrefixArgs $c.Args
        if ($BasePy) { break }
    }
}

if (-not $BasePy) {
    Write-Error "Python 3.10+ (with venv & pip) was not found. Please install Python 3.11+ from https://www.python.org/downloads/ (check 'Add Python to PATH') or open DSH Desktop once to download its runtime."
    exit 1
}
Write-Output "[chemsmith] Using Python: $BasePy"

$HelperSrc = Join-Path $RepoRoot "scripts\dsh_install_helper.py"
$prevEapProf = $ErrorActionPreference
$ErrorActionPreference = "Continue"
try {
    $ProfileLines = & $BasePy -X utf8 $HelperSrc resolve-profiles --dsh-home $DshHome 2>$null
    $ProfExit = [int]$LASTEXITCODE
} finally {
    $ErrorActionPreference = $prevEapProf
}
if ($ProfExit -ne 0) {
    Write-Error "Failed to locate an initialized DSH profile under $DshHome. Launch DSH Desktop once first."
    exit 1
}
$ProfileDirs = @($ProfileLines | ForEach-Object { $_.Trim() } | Where-Object { $_ })
if ($ProfileDirs.Count -eq 0) {
    Write-Error "No DSH profile directories found under $DshHome."
    exit 1
}
Write-Output ("[chemsmith] Target DSH profile(s): " + ($ProfileDirs -join "; "))

$InstallRoot = Join-Path $DshHome "chemsmith"
New-Item -ItemType Directory -Force -Path $InstallRoot | Out-Null

$RuntimePy = $BasePy
if (-not $SkipPip) {
    $TargetVenv = if ($VenvDir) { $VenvDir } else { Join-Path $InstallRoot "venv" }
    $VenvPy = Join-Path $TargetVenv "Scripts\python.exe"
    if (-not (Test-Path $VenvPy)) {
        Write-Output "[chemsmith] Creating virtual environment at $TargetVenv ..."
        Invoke-Native -Exe $BasePy -ArgList @("-m", "venv", $TargetVenv) -FailMessage "venv creation failed"
    }
    $RuntimePy = (Resolve-Path $VenvPy).Path

    Push-Location $RepoRoot
    try {
        Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-c", "import rdkit, PIL, yaml, mcp") -Quiet
        if ($script:LastNativeExit -eq 0) {
            Write-Output "[chemsmith] Required packages already present; installing chemsmith offline..."
            Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "pip", "install", "--no-deps", "--no-build-isolation", "--no-warn-script-location", ".") -FailMessage "offline pip install failed"
        } else {
            Write-Output "[chemsmith] Installing chemsmith[all] (RDKit, Pillow, PyYAML, MCP)..."
            Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "pip", "install", "--upgrade", "--no-warn-script-location", "--progress-bar", "off", "--timeout", "25", "--retries", "1", ".[all]")
            if ($script:LastNativeExit -ne 0) {
                $proxyKeys = @("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "http_proxy", "https_proxy", "all_proxy", "NO_PROXY", "no_proxy")
                $savedProxy = @{}
                foreach ($pk in $proxyKeys) {
                    $item = Get-Item "Env:$pk" -ErrorAction SilentlyContinue
                    $savedProxy[$pk] = if ($item) { $item.Value } else { $null }
                }
                try {
                    foreach ($pk in @("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "http_proxy", "https_proxy", "all_proxy")) {
                        Remove-Item "Env:$pk" -ErrorAction SilentlyContinue
                    }
                    Set-Item "Env:NO_PROXY" "pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com"
                    Set-Item "Env:no_proxy" "pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com"

                    Write-Output "[chemsmith] Default PyPI failed or timed out; retrying Tsinghua mirror without proxy..."
                    Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "pip", "install", "--upgrade", "--no-warn-script-location", "--progress-bar", "off", "--timeout", "25", "--retries", "1", "-i", "https://pypi.tuna.tsinghua.edu.cn/simple", "--trusted-host", "pypi.tuna.tsinghua.edu.cn", ".[all]")
                    if ($script:LastNativeExit -ne 0) {
                        Write-Output "[chemsmith] Tsinghua mirror failed; retrying Aliyun mirror without proxy..."
                        Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "pip", "install", "--upgrade", "--no-warn-script-location", "--progress-bar", "off", "--timeout", "25", "--retries", "1", "-i", "https://mirrors.aliyun.com/pypi/simple/", "--trusted-host", "mirrors.aliyun.com", ".[all]") -FailMessage "pip install failed across PyPI, Tsinghua, and Aliyun mirrors"
                    }
                } finally {
                    foreach ($pk in $proxyKeys) {
                        if ($null -eq $savedProxy[$pk]) {
                            Remove-Item "Env:$pk" -ErrorAction SilentlyContinue
                        } else {
                            Set-Item "Env:$pk" $savedProxy[$pk]
                        }
                    }
                }
            }
        }
    } finally {
        Pop-Location
    }
}

$SkillDir = Join-Path $DshHome "skills\chemsmith"
New-Item -ItemType Directory -Force -Path $SkillDir | Out-Null
Copy-Item -Force (Join-Path $RepoRoot "SKILL.md") (Join-Path $SkillDir "SKILL.md")
Copy-Item -Force (Join-Path $RepoRoot "AI_SETUP.md") (Join-Path $SkillDir "AI_SETUP.md")

$ExamplesDst = Join-Path $InstallRoot "examples"
if (Test-Path (Join-Path $RepoRoot "examples")) {
    New-Item -ItemType Directory -Force -Path $ExamplesDst | Out-Null
    Copy-Item -Force -Recurse (Join-Path $RepoRoot "examples\*") $ExamplesDst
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
        $env:PYTHONPATH = if ($prevPyPath) { "$srcDir;$prevPyPath" } else { $srcDir }
    }
    Write-Output "[chemsmith] Running self-tests (packs & mcp --selftest)..."
    Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "chemsmith", "packs") -FailMessage "chemsmith packs failed"
    Invoke-Native -Exe $RuntimePy -ArgList @("-X", "utf8", "-m", "chemsmith", "mcp", "--selftest") -FailMessage "chemsmith mcp --selftest failed"
} finally {
    $env:PYTHONPATH = $prevPyPath
}

Write-Output ""
Write-Output "[chemsmith] Installation completed successfully!"
Write-Output "[chemsmith] Skill installed at: $SkillDir\SKILL.md"
Write-Output "[chemsmith] IMPORTANT: Please completely close and reopen DeepSeek Harness (DSH) Desktop once to activate ChemSmith."
Write-Output "[chemsmith] To uninstall later, run: $InstallRoot\uninstall.ps1"
