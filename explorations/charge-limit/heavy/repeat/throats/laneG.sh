while kill -0 29940 2>/dev/null; do sleep 1; done
python3 th.py s_O102_014.npz P102 "dl=.7,k0=15,dlmax=.8,lmin=1e-8" > P102.log 2>&1
python3 th.py s_N102_008.npz R102c "dl=.8,k0=0,dlmax=.8,lmin=1e-7,hs=.045,nc=54" > R102c.log 2>&1
