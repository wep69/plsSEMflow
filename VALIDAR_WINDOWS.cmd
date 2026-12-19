@echo off
setlocal
cd /d "%~dp0"
set "PROFILE=%~1"
if not defined PROFILE set "PROFILE=quick"
if not defined RSCRIPT set "RSCRIPT=Rscript.exe"
"%RSCRIPT%" --version
if errorlevel 1 (
  echo Rscript unavailable. Install R or set RSCRIPT to the complete Rscript.exe path.
  pause
  exit /b 3
)
"%RSCRIPT%" --vanilla tools\validate_release.R "%PROFILE%"
set "RESULT=%ERRORLEVEL%"
echo.
echo Exit code: %RESULT%. See validation_status.csv and RELEASE_STATUS.txt in the printed evidence directory.
echo No automatic release authorization. No dependencies installed by this script.
pause
exit /b %RESULT%
