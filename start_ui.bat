@echo off
REM FireGrid UI launcher (double-click). Starts the local web interface and opens your browser.
REM Uses the Python backend if Python can run; otherwise the PowerShell backend (same UI, same C programs).
setlocal
set "PATH=C:\msys64\mingw64\bin;C:\msys64\usr\bin;%PATH%"
cd /d "%~dp0"
if not exist bin\fg_omp.exe (
  echo Building FireGrid first...
  mingw32-make all || (echo Build failed & pause & exit /b 1)
)
echo Starting FireGrid UI at http://127.0.0.1:8765  (close this window to stop)
python -c "import math,json,socket" >nul 2>&1
if %errorlevel%==0 (
  python ui\server.py
) else (
  echo Python is not available here - using the PowerShell backend.
  powershell -NoProfile -ExecutionPolicy RemoteSigned -File ui\server.ps1
)
pause
