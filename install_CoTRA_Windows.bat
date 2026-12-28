@echo off
cd /d "%~dp0" || exit /b 1
Rscript install_cotra_packages.R
pause
