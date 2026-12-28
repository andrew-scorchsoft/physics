while kill -0 16205 2>/dev/null; do sleep 1; done
python3 th.py q_QD10_10.00.npz S10a "dl=.4,dlmax=.9,lmin=1e-7,hs=.07,nc=36,rlag=1." > S10a.log 2>&1
