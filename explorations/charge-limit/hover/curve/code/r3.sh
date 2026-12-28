export OMP_NUM_THREADS=1
python3 t10.py f_R2_N16.pkl "[dict(N=12,s2=-.35,s3=.35,psm=.4),dict(N=16,s2=-.35,s3=.35,psm=.4),dict(N=20,s2=-.35,s3=.35,psm=.4),dict(N=24,s2=-.35,s3=.35,psm=.4)]" > g2.log 2>&1
python3 t10.py f_R3_N16.pkl "[dict(N=16,s2=-.35,s3=.35,psm=.4),dict(N=16,s2=-.25,s3=.25,psm=.3),dict(N=20,s2=-.3,s3=.3,psm=.35),dict(N=24,s2=-.3,s3=.3,psm=.35)]" > g3.log 2>&1
