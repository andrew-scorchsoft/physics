while kill -0 12306 2>/dev/null; do sleep 1; done
python3 qs.py 10. 1.25 A10f "nmax=14" > A10f.log 2>&1
