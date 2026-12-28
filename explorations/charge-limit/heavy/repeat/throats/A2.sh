python3 qD2.py s_M102_000.npz 10 QD10 > QD10.log 2>&1
python3 th.py s_S105b_009.npz S105a "dl=.5,dlmax=.9,lmin=1e-8,hs=.07,nc=36" > S105a.log 2>&1
cd ../x
python3 run.py F10_102 10 1.02 "res=.8,nmax=22,amax=7.9,dlim=.8,cut=.4,knot=3.,K_max=2e5,av=[6.,6.5,7.]" > F10_102.log 2>&1
python3 ad.py sol_V100_004.npz sol_V100_005.npz V100r08 "res=.8,nmax=12,dlim=.8,cut=.4,knot=3.,K_max=3e5" > V100r08.log 2>&1
cd ../d
python3 th.py s_S1005a_005.npz S1005b "dl=.6,dlmax=.8,lmin=5e-7,hs=.055,nc=44" > S1005b.log 2>&1
