python3 rg.py s_T3105_018.npz U3105 "sec=1,dl=.4,dlmax=.7,lmin=1e-9,hs=.06,nc=40,chm=.5,nmax=16,ximax=1e-2" > U3105.log 2>&1
cd ../x; python3 run.py L99 2 .99 "res=1.,nmax=40,amax=14.5,dlim=.6,av=[5.,6.,6.4]" > L99.log 2>&1; cd ../d
python3 rg.py q_N3_1.20.npz T3120 "sec=1,dl=.15,dlmax=.5,lmin=1e-14,amax=20.,hs=.06,nc=40,chm=.5,nmax=60,ximax=1e-2" > T3120.log 2>&1
