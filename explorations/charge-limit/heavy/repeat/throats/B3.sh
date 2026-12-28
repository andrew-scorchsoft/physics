while kill -0 24371 2>/dev/null; do sleep 1; done
python3 th.py s_S105a_012.npz S105c "dl=.9,lmin=1e-30,hs=.055,nc=44,nmax=2,rlag=1.5" > S105c.log 2>&1
while kill -0 24366 2>/dev/null; do sleep 1; done
python3 th.py s_S10a_013.npz S10c "dl=.9,lmin=1e-30,hs=.045,nc=54,nmax=1,rlag=1.5" > S10c.log 2>&1
python3 th.py s_S105a_012.npz S105f "dl=.9,lmin=1e-30,hs=.045,nc=54,nmax=1,rlag=1.5" > S105f.log 2>&1
python3 th.py s_S1005b_008.npz S1005f "dl=.9,lmin=1e-30,hs=.045,nc=54,nmax=1,rlag=1.5" > S1005f.log 2>&1
