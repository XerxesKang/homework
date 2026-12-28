@echo off
setlocal
where uv >nul 2>&1
if errorlevel 1 (
    echo Please install uv first: https://docs.astral.sh/uv/
    pause
    exit /b 1
)
uv run --python 3.12 --with "PySide6>=6.7,<7" "%~dp0litho.py" --desktop
if errorlevel 1 pause
