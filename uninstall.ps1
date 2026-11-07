# MemRBCV viewer uninstaller: unregisters the Explorer integration (current user), removes the desktop shortcut
# and deletes C:\Program Files\MemRBCV-viewer (one UAC prompt; files still in use are deleted at the next reboot).
# Started by uninstall.cmd.

$dst = Join-Path $env:ProgramFiles 'MemRBCV-viewer'
$here = $PSScriptRoot.TrimEnd('\')

foreach ($dll in @((Join-Path $dst 'bin\memrbcv_preview.dll'), (Join-Path $here 'bin\memrbcv_preview.dll'))) {
    if (Test-Path $dll) {
        Start-Process -FilePath "$env:SystemRoot\System32\regsvr32.exe" -ArgumentList '/s', '/u', "`"$dll`"" -Wait | Out-Null
    }
}
Write-Host 'Unregistered preview pane, thumbnails, context menu and .qs2 file type.'
Remove-Item -ErrorAction SilentlyContinue (Join-Path ([Environment]::GetFolderPath('Desktop')) 'MemRBCV viewer.lnk')
Remove-Item -ErrorAction SilentlyContinue (Join-Path ([Environment]::GetFolderPath('Desktop')) 'MemRBCV viewer.memrbcv')
Get-Process -Name 'memrbcv-view', 'prevhost' -ErrorAction SilentlyContinue | Stop-Process -Force -ErrorAction SilentlyContinue
Start-Sleep -Milliseconds 800

if (Test-Path $dst) {
    $del = @"
`$dst = '$($dst -replace "'", "''")'
Add-Type -Namespace W -Name K -MemberDefinition '[DllImport("kernel32.dll", CharSet = CharSet.Unicode)] public static extern bool MoveFileEx(string a, string b, int f);'
Start-Sleep -Seconds 1
Get-ChildItem -Path `$dst -Recurse -File -ErrorAction SilentlyContinue | ForEach-Object {
    try { Remove-Item -LiteralPath `$_.FullName -Force } catch { [W.K]::MoveFileEx(`$_.FullName, `$null, 4) | Out-Null }
}
Get-ChildItem -Path `$dst -Recurse -Directory -ErrorAction SilentlyContinue | Sort-Object { `$_.FullName.Length } -Descending | ForEach-Object {
    try { Remove-Item -LiteralPath `$_.FullName -Force } catch { [W.K]::MoveFileEx(`$_.FullName, `$null, 4) | Out-Null }
}
try { Remove-Item -LiteralPath `$dst -Force -Recurse } catch { [W.K]::MoveFileEx(`$dst, `$null, 4) | Out-Null }
"@
    $enc = [Convert]::ToBase64String([Text.Encoding]::Unicode.GetBytes($del))
    Write-Host "Removing $dst (administrator permission needed) ..."
    try {
        Start-Process -FilePath 'powershell.exe' -Verb RunAs -Wait -WindowStyle Hidden `
            -ArgumentList '-NoProfile', '-ExecutionPolicy', 'Bypass', '-EncodedCommand', $enc | Out-Null
        if (Test-Path (Join-Path $dst 'bin')) {
            Write-Host '  some files are still in use; they will be deleted at the next reboot.' -ForegroundColor Yellow
        } else {
            Write-Host '  removed.' -ForegroundColor Green
        }
    } catch {
        Write-Host '  not removed (no administrator permission).' -ForegroundColor Yellow
    }
}
Write-Host ''
Read-Host 'Press Enter to close' | Out-Null
