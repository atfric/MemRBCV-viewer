@echo off
rem Unregisters the preview handler / thumbnails / context menu and ends the processes that may still hold the DLL,
rem so that the folder can be deleted afterwards.
regsvr32 /s /u "%~dp0bin\memrbcv_preview.dll"
taskkill /f /im memrbcv-view.exe >nul 2>&1
taskkill /f /im prevhost.exe >nul 2>&1
echo Unregistered. If the folder still cannot be deleted, close all Explorer windows
echo (thumbnails may be held by explorer.exe or a "COM Surrogate" dllhost.exe) or sign out and in again.
pause
