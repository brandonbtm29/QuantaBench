@echo off
rem Start QuantaBench without a console window: pythonw from this repo's .venv.
rem The GPU environment (.venv-rocm, made by install_windows.ps1 -Gpu rocm) is not started here: QuantaBench runs its
rem ML stages there by itself, in a helper process (Settings, Compute, GPU environment; ENV-1).
rem Install or repair: powershell -ExecutionPolicy Bypass -File scripts\install_windows.ps1
cd /d "%~dp0"
set "QB_VENV=.venv"
if exist "%QB_VENV%\Scripts\pythonw.exe" (
    start "" "%QB_VENV%\Scripts\pythonw.exe" -m quantabench
) else (
    echo No %QB_VENV% found in %CD%. Install QuantaBench first:
    echo     powershell -ExecutionPolicy Bypass -File scripts\install_windows.ps1
    pause
)
