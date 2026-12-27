while kill -0 8134 2>/dev/null; do sleep 1; done
python3 dt.py - q_Q8_1.1000.npz D110 "direc=-1,ds=.4,dlim=.8,nmax=12" > D110.log 2>&1
python3 dt.py - q_Q8_1.0500.npz D105 "direc=-1,ds=.4,dlim=.8,nmax=12" > D105.log 2>&1
