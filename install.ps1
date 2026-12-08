# MemRBCV viewer installer
#  1. copies bin\, samples\, README.md, LICENSE and the (un)install scripts to C:\Program Files\MemRBCV-viewer
#     (one UAC prompt; existing files are replaced; files still locked by Explorer / the preview host are
#     renamed to *.old and removed at the next install or reboot)
#  2. registers the preview handler, thumbnails, "View with MemRBCV" menu and the .qs2 file type for the current
#     user (HKEY_CURRENT_USER, not elevated) from the Program Files copy
#  3. puts a "MemRBCV viewer" launcher icon on the desktop (no shortcut arrow)
# Started by install.cmd (double-click that one; it runs this script with -ExecutionPolicy Bypass).

$ErrorActionPreference = 'Stop'
$src = $PSScriptRoot.TrimEnd('\')
$dst = Join-Path $env:ProgramFiles 'MemRBCV-viewer'

function Pause-End($code) {
    Write-Host ''
    Read-Host 'Press Enter to close' | Out-Null
    exit $code
}

# any unexpected error: show it and keep the window open (instead of closing at once)
trap {
    Write-Host ''
    Write-Host "ERROR: $($_.Exception.Message)" -ForegroundColor Red
    Write-Host "  at line $($_.InvocationInfo.ScriptLineNumber): $($_.InvocationInfo.Line.Trim())"
    Pause-End 1
}

Write-Host "MemRBCV viewer setup"
Write-Host "  from: $src"
Write-Host "  to:   $dst"
Write-Host ''

if (-not (Test-Path (Join-Path $src 'bin\memrbcv_preview.dll'))) {
    Write-Host "ERROR: bin\memrbcv_preview.dll not found next to install.ps1" -ForegroundColor Red
    Pause-End 1
}

if ($src -ine $dst) {
    # release our files where possible (same-user processes, no elevation needed)
    Get-Process -Name 'memrbcv-view', 'prevhost' -ErrorAction SilentlyContinue | Stop-Process -Force -ErrorAction SilentlyContinue
    Start-Sleep -Milliseconds 500

    $copy = @"
`$ErrorActionPreference = 'Stop'
`$src = '$($src -replace "'", "''")'
`$dst = '$($dst -replace "'", "''")'
`$log = Join-Path `$env:TEMP 'memrbcv-install.log'
try {
    New-Item -ItemType Directory -Force -Path `$dst | Out-Null
    # leftovers of earlier updates
    Get-ChildItem -Path `$dst -Recurse -Filter '*.old' -ErrorAction SilentlyContinue | Remove-Item -Force -ErrorAction SilentlyContinue
    `$items = @('bin', 'samples', 'README.md', 'LICENSE', 'install.cmd', 'install.ps1', 'uninstall.cmd', 'uninstall.ps1')
    foreach (`$it in `$items) {
        `$p = Join-Path `$src `$it
        if (-not (Test-Path `$p)) { continue }
        `$files = if (Test-Path `$p -PathType Container) { Get-ChildItem -Path `$p -Recurse -File } else { Get-Item `$p }
        foreach (`$f in `$files) {
            `$rel = `$f.FullName.Substring(`$src.Length).TrimStart('\')
            if (`$rel -like 'bin\linux\*') { continue }   # Linux binary not needed on Windows
            `$t = Join-Path `$dst `$rel
            New-Item -ItemType Directory -Force -Path (Split-Path `$t) | Out-Null
            try {
                Copy-Item -LiteralPath `$f.FullName -Destination `$t -Force
            } catch {
                # file in use (DLL loaded by Explorer / prevhost): a loaded file can be renamed, not overwritten
                `$old = `$t + '.' + (Get-Date -Format 'yyyyMMddHHmmss') + '.old'
                Rename-Item -LiteralPath `$t -NewName (Split-Path `$old -Leaf) -Force
                Copy-Item -LiteralPath `$f.FullName -Destination `$t -Force
            }
        }
    }
    'ok' | Set-Content `$log
} catch {
    ('ERROR: ' + `$_.Exception.Message) | Set-Content `$log
    exit 1
}
"@
    $enc = [Convert]::ToBase64String([Text.Encoding]::Unicode.GetBytes($copy))
    $log = Join-Path $env:TEMP 'memrbcv-install.log'
    Remove-Item $log -ErrorAction SilentlyContinue
    Write-Host 'Copying to Program Files (administrator permission needed) ...'
    try {
        $p = Start-Process -FilePath 'powershell.exe' -Verb RunAs -Wait -PassThru -WindowStyle Hidden `
            -ArgumentList '-NoProfile', '-ExecutionPolicy', 'Bypass', '-EncodedCommand', $enc
    } catch {
        Write-Host 'Cancelled: no administrator permission, nothing was installed.' -ForegroundColor Yellow
        Pause-End 1
    }
    # verify by content (the elevated process may run under another account with another TEMP)
    $same = $true
    foreach ($f in @('bin\memrbcv-view.exe', 'bin\memrbcv_preview.dll')) {
        $a = Join-Path $src $f; $b = Join-Path $dst $f
        if (-not (Test-Path $b) -or (Get-FileHash $a).Hash -ne (Get-FileHash $b).Hash) { $same = $false }
    }
    if ($p.ExitCode -ne 0 -or -not $same) {
        $res = if (Test-Path $log) { Get-Content $log -Raw } else { "exit code $($p.ExitCode)" }
        Write-Host "Copy failed: $res" -ForegroundColor Red
        Pause-End 1
    }
    Write-Host "  copied." -ForegroundColor Green
}

# per-user registration from the installed copy
$dll = Join-Path $dst 'bin\memrbcv_preview.dll'
$exe = Join-Path $dst 'bin\memrbcv-view.exe'
Write-Host 'Registering preview pane, thumbnails, context menu and the .qs2 file type (current user) ...'
$r = Start-Process -FilePath "$env:SystemRoot\System32\regsvr32.exe" -ArgumentList '/s', "`"$dll`"" -Wait -PassThru
if ($r.ExitCode -ne 0) {
    Write-Host "  regsvr32 failed (exit code $($r.ExitCode))" -ForegroundColor Red
    Pause-End 1
}
Write-Host '  registered.' -ForegroundColor Green

# desktop launcher: a small file of the registered type .memrbcv (viewer icon, no shortcut arrow; double click
# starts the viewer, files dropped on it are opened). Replaces the .lnk shortcut of earlier versions.
$desk = [Environment]::GetFolderPath('Desktop')
Remove-Item -ErrorAction SilentlyContinue (Join-Path $desk 'MemRBCV viewer.lnk')
$launcher = Join-Path $desk 'MemRBCV viewer.memrbcv'
"MemRBCV viewer launcher -> $exe" | Set-Content -LiteralPath $launcher -Encoding ASCII
Write-Host "Desktop icon: $launcher"

Write-Host ''
Write-Host 'Done. In Explorer enable the preview pane (Alt+P) and select a .qs2 / .rds file.'
Write-Host 'If old icons or previews persist, restart Explorer (or sign out and in again).'
if ($src -ine $dst) { Write-Host "This source folder is no longer needed for running the viewer." }
Pause-End 0
