#!/usr/bin/env bash
set -euo pipefail

python3 checks/check_links.py --check --ca
python3 -m unittest discover -s checks -p 'test_*.py' -v
julia --project=checks checks/test_common.jl
