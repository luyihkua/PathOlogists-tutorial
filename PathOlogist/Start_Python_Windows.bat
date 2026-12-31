@echo off
rem Starts PathOlogist on Windows. Keep this file in the folder PathOlogist.
rem The first start prepares a Python environment in the folder python\venv.
setlocal
cd /d "%~dp0python" 2>nul || goto nofolder
if not exist pathologist\__main__.py goto nofolder
set "PY=venv\Scripts\python.exe"
if exist "%PY%" goto check
echo First start: preparing Python. This takes a few minutes and needs the internet.
where py >nul 2>nul && py -m venv --clear venv
if not exist "%PY%" python -m venv --clear venv
if not exist "%PY%" goto nopython
:check
"%PY%" -c "import sys; sys.exit(sys.version_info < (3, 10))"
if errorlevel 1 goto oldpython
"%PY%" -c "import numpy, scipy, matplotlib, PySide6" >nul 2>nul
if not errorlevel 1 goto start
"%PY%" -m pip install -r requirements.txt
if errorlevel 1 goto noinstall
:start
"%PY%" -m pathologist %*
if errorlevel 1 pause
exit /b
:nofolder
echo The folder "python" was not found. Unzip the package completely and keep this file in it.
pause
exit /b 1
:nopython
echo Python was not found. Install the Python install manager from
echo https://www.python.org/downloads/windows/ and start this file again.
pause
exit /b 1
:oldpython
rmdir /s /q venv
echo This needs Python 3.10 or later, 64-bit. Install a newer Python from
echo https://www.python.org/downloads/windows/ and start this file again.
pause
exit /b 1
:noinstall
echo The Python packages could not be installed. Check the internet connection and that
echo Python is a 64-bit version, 3.10 to 3.15. Then start this file again.
pause
exit /b 1
