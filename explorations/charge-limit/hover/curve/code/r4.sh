export OMP_NUM_THREADS=1
C="[.35,1.4,2.4,3.6,5.,7.]"
python3 contR.py 16 y_R2_N20.pkl "dict(s2=-.35,s3=.35,psm=.4,cbl=$C)" 2 2.08 2.17 2.27 2.38 2.5 2.6 2.7 2.8 2.9 3 3.12 3.25 3.4 3.55 3.7 3.85 4 4.2 4.4 4.6 4.8 5 > h16.log 2>&1
python3 contR.py 20 h_R3_N16.pkl "dict(s2=-.35,s3=.35,psm=.4,cbl=$C)" 3 > h20.log 2>&1
python3 contR.py 24 h_R3_N20.pkl "dict(s2=-.35,s3=.35,psm=.4,cbl=$C)" 3 > h24.log 2>&1
