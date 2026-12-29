#!/bin/sh
set -eu
APP_ROOT="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
if [ ! -x "$APP_ROOT/.venv/bin/python" ]; then
  echo "First run setup: python3 -m venv .venv, then .venv/bin/python -m pip install -r requirements.txt (inside this folder)."
  exit 1
fi
exec "$APP_ROOT/.venv/bin/python" -B "$APP_ROOT/launch.py" "$@"
