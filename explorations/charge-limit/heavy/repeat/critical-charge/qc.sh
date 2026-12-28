while kill -0 28298 2>/dev/null; do sleep 1; done
python3 dq.py sol_Q1a_006.npz 1.0021 G6_1.0021 .002 "nq=2,res=1.,nmax=26,amax=1.4,dlim=.6,K_max=1e7,dsmax=1." > G6_1.0021.log 2>&1
python3 dq.py sol_Q1a_006.npz 1.0015 G6_1.0015 .002 "nq=2,res=1.,nmax=12,amax=1.4,dlim=.6,K_max=1e7,dsmax=1." > G6_1.0015.log 2>&1
python3 dq.py ../../x/sol_F7_1._000.npz 1.0026 G7_1.0026 .005 "nq=2,res=1.,nmax=26,amax=9.,dlim=.6,K_max=1e7,dsmax=1." > G7_1.0026.log 2>&1
python3 dq.py ../../x/sol_F7_1._000.npz 1.0018 G7_1.0018 .005 "nq=2,res=1.,nmax=12,amax=9.,dlim=.6,K_max=1e7,dsmax=1." > G7_1.0018.log 2>&1
