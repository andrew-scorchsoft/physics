while kill -0 19780 2>/dev/null; do sleep 1; done
python3 qth.py s_D110L_006.npz 1.09,1.08,1.07 U8 .5 > U8.log 2>&1
python3 qth.py s_S100a_009.npz 0.99,0.98,0.97 U8b .5 > U8b.log 2>&1
