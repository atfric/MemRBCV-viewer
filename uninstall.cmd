@echo off
rem Unregisters the MemRBCV viewer (current user), removes the desktop shortcut and C:\Program Files\MemRBCV-viewer.
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0uninstall.ps1"
if errorlevel 1 pause
