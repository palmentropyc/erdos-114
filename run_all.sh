#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p logs
PYTHONDONTWRITEBYTECODE=1 python3 verify_all.py > logs/verify_all.log
PYTHONDONTWRITEBYTECODE=1 python3 verify_independent.py > logs/verify_independent.log
cat logs/verify_all.log
echo "------------------------------------------------------------"
cat logs/verify_independent.log
