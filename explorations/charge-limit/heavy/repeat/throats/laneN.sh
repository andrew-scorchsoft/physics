while kill -0 1409 2>/dev/null; do sleep 1; done
python3 th.py q_QT8_1.0100.npz S101a "dl=.4,dlmax=.8,lmin=5e-7,hs=.07,nc=36" > S101a.log 2>&1
python3 th.py s_S100_005.npz S100a "dl=.6,dlmax=.8,lmin=5e-7,hs=.07,nc=36" > S100a.log 2>&1
python3 th.py q_QT8_1.0050.npz S1005a "dl=.4,dlmax=.8,lmin=5e-7,hs=.07,nc=36" > S1005a.log 2>&1
python3 th.py s_S100_005.npz S100c "dl=.6,dlmax=.8,lmin=1e-5,hs=.045,nc=54" > S100c.log 2>&1
