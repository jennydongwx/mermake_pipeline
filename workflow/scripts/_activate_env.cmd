@echo off
rem Activate the conda environment for pipeline steps 2-6 on any Windows PC.
rem Called by the run_*.cmd launchers. Override either setting before running:
rem   set MERMAKE_CONDA_ROOT=C:\path\to\miniconda3   (folder containing Scripts\activate.bat)
rem   set MERMAKE_ENV=my-env-name
rem Defaults: the conda install that CONDA_EXE points to, else the first of the
rem usual install folders; environment mermake-pipeline if it exists, else cellpose_upgrade.

if not defined MERMAKE_CONDA_ROOT if defined CONDA_EXE for %%F in ("%CONDA_EXE%\..\..") do set "MERMAKE_CONDA_ROOT=%%~fF"
if not defined MERMAKE_CONDA_ROOT for %%D in ("%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3" "%USERPROFILE%\miniforge3" "%ProgramData%\anaconda3" "%ProgramData%\miniconda3" "%ProgramData%\miniforge3" "C:\anaconda3" "C:\miniconda3") do if not defined MERMAKE_CONDA_ROOT if exist "%%~D\Scripts\activate.bat" set "MERMAKE_CONDA_ROOT=%%~D"
if not defined MERMAKE_CONDA_ROOT (
    echo ERROR: no conda installation found. Set MERMAKE_CONDA_ROOT to the folder containing Scripts\activate.bat. 1>&2
    exit /b 1
)
if not exist "%MERMAKE_CONDA_ROOT%\Scripts\activate.bat" (
    echo ERROR: "%MERMAKE_CONDA_ROOT%\Scripts\activate.bat" not found; check MERMAKE_CONDA_ROOT. 1>&2
    exit /b 1
)
if not defined MERMAKE_ENV if exist "%MERMAKE_CONDA_ROOT%\envs\mermake-pipeline\python.exe" set "MERMAKE_ENV=mermake-pipeline"
if not defined MERMAKE_ENV set "MERMAKE_ENV=cellpose_upgrade"

call "%MERMAKE_CONDA_ROOT%\Scripts\activate.bat" %MERMAKE_ENV%
if errorlevel 1 (
    echo ERROR: could not activate conda environment "%MERMAKE_ENV%" from "%MERMAKE_CONDA_ROOT%". 1>&2
    exit /b 1
)
exit /b 0
