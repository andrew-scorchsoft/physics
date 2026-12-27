export OMP_NUM_THREADS=1
while pgrep -f "python3 nohole.py 20 1.55" >/dev/null; do sleep 5; done
python3 one.py 20 s_R0.0205_N16.pkl s_R0.014_N16.pkl s_R0.0105_N16.pkl s_R0.0078_N16.pkl s_R0.025_N16.pkl > one20.log 2>&1
python3 one.py 24 o_R0.0105_N20.pkl f_R0.03_N20.pkl f_R0.05_N20.pkl > one24.log 2>&1
