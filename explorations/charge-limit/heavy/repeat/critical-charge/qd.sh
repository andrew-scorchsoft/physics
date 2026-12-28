while kill -0 28297 2>/dev/null; do sleep 1; done
python3 st.py fold_D7c_7.3750_r1.npz st7.npz .1 > st7.log 2>&1
cd ../o; python3 od.py ../x/st6.npz 60 .04 .05 O6b > O6b.log 2>&1
python3 od.py ../x/st7.npz 44 .055 .05 O7a > O7a.log 2>&1
