@echo off
setlocal
title EVSEL live screening demo
cd /d "%~dp0baseline"

if not exist "%~dp0.venv\Scripts\teratogen-screen.exe" (
  echo.
  echo The virtual environment was not found at:
  echo   %~dp0.venv
  echo.
  echo Follow the setup commands in README.md first.
  pause
  exit /b 1
)

echo.
echo Starting the local EVSEL demo...
echo Keep this window open while presenting.
echo.
"%~dp0.venv\Scripts\teratogen-screen.exe" demo %*

echo.
echo Demo stopped.
pause
