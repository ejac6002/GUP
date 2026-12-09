@echo off
setlocal
set "ROOT=%~dp0"
if "%ROOT:~-1%"=="\" set "ROOT=%ROOT:~0,-1%"
set "PATH=%ROOT%\tools\win64;%PATH%"
set "PYTHONPATH=%ROOT%\src;%PYTHONPATH%"
cd /d "%ROOT%"
if not exist "%ROOT%\.venv\Scripts\pythonw.exe" (
  echo Genomic Uniquity Pipeline is not installed yet.
  echo Run packaging\windows\Install Genomic Uniquity Pipeline.bat
  pause
  exit /b 1
)
start "" "%ROOT%\.venv\Scripts\pythonw.exe" -m genomic_uniquity_pipeline.app
