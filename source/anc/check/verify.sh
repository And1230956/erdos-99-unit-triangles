#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B constants.py
python3 -B symmetry.py
python3 -B free-check.py
python3 -B derivative.py
cmp bounds.json regenerated.json
python3 -B test_derivative.py
python3 -B format.py
python3 -B make_tables.py
"${CXX:-g++}" -O3 -std=c++20 -Wall -Wextra check.cpp -o check
python3 -B cover.py "${1:-1}"

