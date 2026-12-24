@echo off
setlocal

rem Starts the Linux copy directly in its Conda environment.
rem Update these paths if the WSL username, environment, or app folder changes.
set "CONDA_EXE=/home/ryankern9/anaconda3/bin/conda"
set "APP_SCRIPT=/home/ryankern9/work/AutoSAR_Dock_Working/run_app.py"

wsl.exe -- bash -lc "%CONDA_EXE% run --no-capture-output -n autosardock python %APP_SCRIPT%"
set "APP_EXIT=%ERRORLEVEL%"

if not "%APP_EXIT%"=="0" (
    echo.
    echo AutoSAR Dock did not start. Check the messages above.
    pause
)

exit /b %APP_EXIT%
