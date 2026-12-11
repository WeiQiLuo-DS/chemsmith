param(
    [string]$DshHome = ""
)

$ErrorActionPreference = "Stop"
if (Get-Variable -Name PSNativeCommandUseErrorActionPreference -ErrorAction SilentlyContinue) {
    $PSNativeCommandUseErrorActionPreference = $false
}

if (-not $DshHome) {
    if ($env:DSH_HOME) {
        $DshHome = $env:DSH_HOME
    } else {
        $userHome = if ($HOME) { $HOME } else { $env:USERPROFILE }
        $DshHome = Join-Path $userHome ".dsh"
    }
}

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
        if ($resolved -match "WindowsApps") { return $null }
        $probeArgs = @()
        if ($PrefixArgs) { $probeArgs += $PrefixArgs }
        $probeArgs += @("-c", "import sys; print(sys.version_info[0]); print(sys.executable)")
        $out = @(& $resolved @probeArgs 2>$null)
        if ($LASTEXITCODE -eq 0 -and $out.Count -ge 2) {
            $majorStr = ([string]$out[-2]).Trim()
            $exeOut = ([string]$out[-1]).Trim()
            $major = 0
            if ([int]::TryParse($majorStr, [ref]$major) -and $major -ge 3 -and $exeOut -and ($exeOut -notmatch "WindowsApps")) {
                return $exeOut
            }
        }
    } catch {
        return $null
    } finally {
        $ErrorActionPreference = $prevEap
    }
    return $null
}

$InstallRoot = Join-Path $DshHome "chemsmith"
$SkillDir = Join-Segments $DshHome @("skills", "chemsmith")
$TargetVenv = Join-Path $InstallRoot "venv"

$HelperCandidates = @(
    (Join-Path $InstallRoot "dsh_install_helper.py"),
    (Join-Segments $PSScriptRoot @("scripts", "dsh_install_helper.py"))
)
$Helper = $HelperCandidates | Where-Object { Test-Path $_ } | Select-Object -First 1

$PyCandidates = @(
    @{ Exe = (Join-Segments $TargetVenv @("Scripts", "python.exe")); Args = @() },
    @{ Exe = (Join-Segments $TargetVenv @("bin", "python")); Args = @() },
    @{ Exe = (Join-Segments $DshHome @("runtime", "python", "python.exe")); Args = @() },
    @{ Exe = (Join-Segments $DshHome @("runtime", "python", "bin", "python3")); Args = @() },
    @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "python.exe")); Args = @() },
    @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "bin", "python3")); Args = @() },
    @{ Exe = (Join-Segments $DshHome @("dsh-runtimes", "dsh-primary-runtime", "dependencies", "python", "python")); Args = @() }
)
$runtimeRoot = Join-Path $DshHome "dsh-runtimes"
if (Test-Path $runtimeRoot) {
    Get-ChildItem -Path $runtimeRoot -Directory -ErrorAction SilentlyContinue | ForEach-Object {
        $PyCandidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "python.exe")); Args = @() }
        $PyCandidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "bin", "python3")); Args = @() }
        $PyCandidates += @{ Exe = (Join-Segments $_.FullName @("dependencies", "python", "python")); Args = @() }
    }
}
$PyCandidates += @(
    @{ Exe = "py"; Args = @("-3") },
    @{ Exe = "python3"; Args = @() },
    @{ Exe = "python"; Args = @() }
)

$Py = $null
foreach ($c in $PyCandidates) {
    $Py = Test-PythonCandidate -Exe $c.Exe -PrefixArgs $c.Args
    if ($Py) { break }
}

if ($Helper -and $Py) {
    Invoke-Native -Exe $Py -ArgList @("-X", "utf8", $Helper, "unregister", "--dsh-home", $DshHome)
    if ($script:LastNativeExit -ne 0) {
        [Console]::Error.WriteLine("[chemsmith] ERROR: Failed to unregister ChemSmith from DSH profiles (exit code $script:LastNativeExit). Aborting uninstall before removing install directories.")
        exit 1
    }
} else {
    $patchFilesToCheck = @()
    $rootPatch = Join-Path $DshHome "cordis.patch.yml"
    if (Test-Path $rootPatch) { $patchFilesToCheck += $rootPatch }
    $profilesRoot = Join-Path $DshHome "profiles"
    if (Test-Path $profilesRoot) {
        Get-ChildItem -Path $profilesRoot -Directory -ErrorAction SilentlyContinue | ForEach-Object {
            $pf = Join-Path $_.FullName "cordis.patch.yml"
            if (Test-Path $pf) { $patchFilesToCheck += $pf }
        }
    }
    $hasChemsmithPatch = $false
    foreach ($pf in $patchFilesToCheck) {
        $txt = Get-Content -Path $pf -Raw -ErrorAction SilentlyContinue
        if ($txt -and ($txt -match "chemsmith")) {
            $hasChemsmithPatch = $true
            break
        }
    }
    if ($hasChemsmithPatch) {
        [Console]::Error.WriteLine("[chemsmith] ERROR: Python 3 or dsh_install_helper.py was not found, and chemsmith entries exist in cordis.patch.yml under $DshHome. Aborting uninstall to avoid leaving stale DSH configuration.")
        exit 1
    }
    $patchGlob = Join-Segments $DshHome @("profiles", "*", "cordis.patch.yml")
    Write-Warning "Python or dsh_install_helper.py not found; please remove any '# BEGIN chemsmith' block from $patchGlob if present."
}

if (Test-Path $SkillDir) {
    Remove-Item -Recurse -Force $SkillDir
    Write-Output "[chemsmith] Removed $SkillDir"
}
$ExoBridgeDst = Join-Segments $DshHome @("workbench-v2", "parts", "chemsmith.mjs")
if (Test-Path -Path $ExoBridgeDst -PathType Leaf) {
    Remove-Item -Force $ExoBridgeDst
    Write-Output "[chemsmith] Removed $ExoBridgeDst"
}
if (Test-Path $InstallRoot) {
    Remove-Item -Recurse -Force $InstallRoot
    Write-Output "[chemsmith] Removed $InstallRoot"
}

Write-Output "[chemsmith] Uninstall complete. Restart DeepSeek Harness (DSH) to apply."
