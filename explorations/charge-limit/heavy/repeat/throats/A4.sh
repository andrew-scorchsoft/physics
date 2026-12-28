while kill -0 16761 2>/dev/null; do sleep 1; done
python3 th.py s_D6L_010.npz D6m "dl=.5,lmin=1e-30,hs=.055,nc=44,nmax=2,rlag=1.5" > D6m.log 2>&1
python3 th.py s_O110_013.npz D110m "dl=.6,dlmax=1.,lmin=1e-14,hs=.055,nc=44,nmax=3,rlag=1.5" > D110m.log 2>&1
