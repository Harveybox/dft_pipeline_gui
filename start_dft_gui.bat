@echo off
setlocal
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0setup_and_start.ps1" %*
if errorlevel 1 pause
