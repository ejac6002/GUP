@echo off
cd /d "%~dp0"
echo GUP Windows installer 6
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0packaging\windows\setup.ps1"
if errorlevel 1 (
  echo.
  echo The installer stopped. The message above says what to fix.
  pause
  exit /b 1
)
