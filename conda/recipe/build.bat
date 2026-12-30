@echo off
setlocal

set "CHIANTI_TOOLS_NATIVE=required"
set "CHIANTI_TOOLS_NO_PROMPT=1"
if not defined CPU_COUNT set "CPU_COUNT=2"
set "CHIANTI_TOOLS_NATIVE_JOBS=%CPU_COUNT%"
set "PYTHONUTF8=1"
set "PYTHONIOENCODING=utf-8"

if not defined CXX exit /b 1
if not defined FC exit /b 1
if not defined PYTHON exit /b 1

%CXX% --version
if errorlevel 1 exit /b 1

%FC% --version
if errorlevel 1 exit /b 1

make --version
if errorlevel 1 exit /b 1

"%PYTHON%" -m pip install . --no-deps --no-build-isolation --no-cache-dir -vv

if errorlevel 1 exit /b 1

endlocal
