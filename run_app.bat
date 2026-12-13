@echo off
REM PhytoProfiler launcher for Windows. First run: creates a virtual environment, installs packages,
REM and asks you to create the first administrator account.
cd /d "%~dp0"
if not exist .venv (
    echo Creating virtual environment...
    python -m venv .venv
    call .venv\Scripts\activate.bat
    python -m pip install --upgrade pip
    pip install -r requirements.txt
) else (
    call .venv\Scripts\activate.bat
)
if not exist .streamlit\secrets.toml (
    echo.
    echo No user accounts yet - create the first ADMIN account now.
    python make_user.py
)
streamlit run app.py
pause
