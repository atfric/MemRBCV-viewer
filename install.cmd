@echo off
rem Registers the MemRBCV Explorer preview handler + thumbnails and the "View with MemRBCV" context menu
rem for .qs2 .qdata .rds .RData .rda .rdat -- per user (HKEY_CURRENT_USER), no administrator rights needed.
echo %~dp0 | find /i "OneDrive" >nul && echo WARNING: this folder is inside OneDrive. Better copy MemRBCV-viewer to e.g. C:\Tools first. && echo.
regsvr32 "%~dp0bin\memrbcv_preview.dll"
echo.
echo Done. In Explorer enable the preview pane (Alt+P) and select a .qs2 / .rds file.
echo If nothing shows, restart Explorer (or sign out and in again).
pause
