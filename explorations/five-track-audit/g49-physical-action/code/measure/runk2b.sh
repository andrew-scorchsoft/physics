while pgrep -f runk2.sh >/dev/null; do sleep 2; done
for a in "k2 400 600 0.9 31" "k2 400 600 0.9 32" "k2 400 600 1.0 33" "k2 400 600 0.9 34" "k2lit 400 300 0.9 41" "k2 400 600 1.0 35" "k2 400 600 1.0 36" "k2 400 600 0.9 37" "k2 400 600 0.9 38"; do
python3 -I -c "import sys;sys.path.insert(0,'.');sys.argv=['ais.py']+'$a'.split();exec(open('ais.py').read())"; done
