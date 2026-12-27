while pgrep -f "A10f nmax" >/dev/null; do sleep 1; done
python3 ref.py A9.5 6 1. R9.5 .05 9 > R9.5.log 2>&1
python3 ref.py A10m 6 1. R10m .05 8 > R10m.log 2>&1
