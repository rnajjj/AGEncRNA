@echo off
setlocal
python -c "import sys; sys.exit(0 if sys.version_info[:2] in ((3,12),(3,13)) and sys.maxsize > 2**32 else 1)" >nul 2>nul
if not errorlevel 1 goto python_path
py -3.12 -c "import sys; sys.exit(0 if sys.maxsize > 2**32 else 1)" >nul 2>nul
if not errorlevel 1 goto python_312
py -3.13 -c "import sys; sys.exit(0 if sys.maxsize > 2**32 else 1)" >nul 2>nul
if not errorlevel 1 goto python_313
echo No compatible Python found. Install 64-bit Python 3.12 or 3.13 with venv support.
pause
exit /b 1
:python_path
python "%~dp0launch.py" start %*
goto finished
:python_312
py -3.12 "%~dp0launch.py" start %*
goto finished
:python_313
py -3.13 "%~dp0launch.py" start %*
:finished
set "result=%errorlevel%"
if not "%result%"=="0" (
    echo Startup failed. See .runtime\logs\server.log and the message above.
    pause
)
exit /b %result%
endlocal
