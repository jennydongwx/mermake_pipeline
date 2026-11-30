@echo off
setlocal

call "%~dp0_activate_env.cmd"
if errorlevel 1 exit /b %errorlevel%

set "PYTHONPATH=%~dp0..\..\src"
python -m mermake_pipeline.segmentation_cli %*
exit /b %errorlevel%
