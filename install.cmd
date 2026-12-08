@echo off
rem Installs the MemRBCV viewer to C:\Program Files\MemRBCV-viewer (one UAC prompt, replaces older files) and
rem registers the Explorer preview pane, thumbnails, context menu, .qs2 file type and a desktop icon for the current user.
rem Double-click this file (not install.ps1: Windows does not run .ps1 scripts by double click / under its default
rem execution policy, and such a window closes at once).
setlocal
rem files downloaded or synced from elsewhere may carry the "from the internet" mark: remove it for this folder
powershell -NoProfile -ExecutionPolicy Bypass -Command "Get-ChildItem -LiteralPath '%~dp0.' -Recurse -File -ErrorAction SilentlyContinue | Unblock-File -ErrorAction SilentlyContinue"
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1"
if errorlevel 1 (
  echo.
  echo The installation did not complete ^(see the messages above^).
  pause
)
endlocal
