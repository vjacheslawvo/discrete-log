@echo off
chcp 65001 >nul
cd /d "%~dp0"
python discrete_log.py
pause
