@echo off
rem Installs the MemRBCV viewer to C:\Program Files\MemRBCV-viewer (one UAC prompt, replaces older files) and
rem registers the Explorer preview pane, thumbnails, context menu, .qs2 file type and a desktop shortcut for the current user.
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1" & exit /b
