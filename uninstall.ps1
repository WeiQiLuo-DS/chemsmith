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

$InstallRoot = Join-Path $DshHome "chemsmith"
$SkillDir = Join-Path $DshHome "skills\chemsmith"

$HelperCandidates = @(
    (Join-Path $InstallRoot "dsh_install_helper.py"),
    (Join-Path $PSScriptRoot "scripts\dsh_install_helper.py")
)
$Helper = $HelperCandidates | Where-Object { Test-Path $_ } | Select-Object -First 1

$PyCandidates = @(
    (Join-Path $InstallRoot "venv\Scripts\python.exe"),
    "python",
    "python3",
    (Join-Path $DshHome "dsh-runtimes\dsh-primary-runtime\dependencies\python\python.exe")
)
$Py = $null
foreach ($c in $PyCandidates) {
    $cmd = Get-Command $c -ErrorAction SilentlyContinue
    $p = if ($cmd) { $cmd.Source } elseif (Test-Path $c) { $c } else { $null }
    if ($p) {
        $Py = $p
        break
    }
}

if ($Helper -and $Py) {
    $prevEapU = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try {
        & $Py -X utf8 $Helper unregister --dsh-home $DshHome
        $unExit = [int]$LASTEXITCODE
    } finally {
        $ErrorActionPreference = $prevEapU
    }
    if ($unExit -ne 0) {
        Write-Warning "Helper unregister returned exit code $unExit"
    }
} else {
    Write-Warning "Python or dsh_install_helper.py not found; please remove any '# BEGIN chemsmith' block from $DshHome\profiles\*\cordis.patch.yml if present."
}

if (Test-Path $SkillDir) {
    Remove-Item -Recurse -Force $SkillDir
    Write-Output "[chemsmith] Removed $SkillDir"
}
if (Test-Path $InstallRoot) {
    Remove-Item -Recurse -Force $InstallRoot
    Write-Output "[chemsmith] Removed $InstallRoot"
}

Write-Output "[chemsmith] Uninstall complete. Restart DeepSeek Harness (DSH) to apply."
