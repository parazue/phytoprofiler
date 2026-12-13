#!/usr/bin/env bash
# PhytoProfiler launcher for macOS / Linux.
cd "$(dirname "$0")"
if [ ! -d .venv ]; then
  python3 -m venv .venv
  source .venv/bin/activate
  pip install --upgrade pip
  pip install -r requirements.txt
else
  source .venv/bin/activate
fi
if [ ! -f .streamlit/secrets.toml ]; then
  echo "No user accounts yet - create the first ADMIN account now."
  python make_user.py
fi
streamlit run app.py
