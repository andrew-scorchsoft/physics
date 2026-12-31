for a in "k2 400 400 0.8 21" "k2 400 400 1.0 22" "k2 400 400 1.2 23" "k2 400 400 1.0 24"; do
python3 -I -c "import sys;sys.path.insert(0,'.');sys.argv=['ais.py']+'$a'.split();exec(open('ais.py').read())"; done
