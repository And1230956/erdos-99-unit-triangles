#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 -B format.py
python3 -B make_tables.py
python3 -B free-check.py
python3 -B audit-free.py
cd audit
python3 -B endpoints.py
python3 -B boxes.py
python3 -B singular.py
python3 -B rays.py
python3 -B bridge.py
echo "Supplementary arithmetic checks passed."
