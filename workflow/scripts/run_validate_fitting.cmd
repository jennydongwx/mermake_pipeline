@echo off
setlocal

call "C:\Users\RenLabUser\anaconda3\Scripts\activate.bat" mermake_H0
if errorlevel 1 exit /b %errorlevel%

python "%~dp0validate_fitting.py" %*
exit /b %errorlevel%
