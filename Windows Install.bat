@echo off
cd /d "%~dp0"
echo GUP Windows installer 7
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0source\packaging\windows\setup.ps1"
if errorlevel 1 (
  echo.
  echo The installer stopped. The message above says what to fix.
  pause
  exit /b 1
)
