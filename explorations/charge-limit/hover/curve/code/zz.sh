export OMP_NUM_THREADS=1
C="s2=-.4,s3=.4,psm=.5,cbl=[.4,1.4,2.6,4.2,6.5]"
python3 t10.py f_R1.284_N20.pkl "[dict(N=16,$C),dict(N=20,$C),dict(N=24,$C)]" > z1284.log 2>&1
python3 t10.py f_R1.442_N20.pkl "[dict(N=16,$C),dict(N=20,$C),dict(N=24,$C)]" > z1442.log 2>&1
python3 coldrun.py .0205 20 -16 1.2 > coldsm.log 2>&1
python3 coldrun.py .0078 20 -17 1.2 >> coldsm.log 2>&1
