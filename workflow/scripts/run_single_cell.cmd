@echo off
setlocal

call "C:\Users\RenLabUser\anaconda3\Scripts\activate.bat" cellpose_upgrade
if errorlevel 1 exit /b %errorlevel%

set "PYTHONPATH=%~dp0..\..\src"
python -m mermake_pipeline.single_cell_cli %*
exit /b %errorlevel%
