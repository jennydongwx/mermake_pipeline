@echo off
setlocal

rem Match an Anaconda Prompt run:
rem   conda activate mermake_H0
rem   mermake settings.toml
call "C:\Users\RenLabUser\anaconda3\Scripts\activate.bat" mermake_H0
if errorlevel 1 exit /b %errorlevel%

if /I "%~1"=="--check" (
    where mermake
    python -c "import importlib.metadata, sys; print(sys.executable); print('MERMAKE ' + importlib.metadata.version('mermake'))"
    exit /b %errorlevel%
)

if "%~1"=="" (
    echo Usage: run_mermake.cmd SETTINGS.toml 1>&2
    exit /b 2
)

if not exist "%~1" (
    echo MERMAKE settings file does not exist: %~1 1>&2
    exit /b 2
)

mermake "%~1"
exit /b %errorlevel%
