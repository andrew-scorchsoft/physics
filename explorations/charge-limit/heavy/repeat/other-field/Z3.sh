while kill -0 15588 2>/dev/null; do sleep 1; done
cd ../x
python3 dq.py sol_B2_007.npz .99 L99 .05 "nq=3,res=1.,nmax=40,amax=14.5,dlim=.6" > L99.log 2>&1
python3 dq.py sol_B2_007.npz .99 L99b -.02 "nq=3,res=1.,nmax=8,amin=6.322,dlim=.6" > L99b.log 2>&1
cd ../d
for i in 010; do python3 rg.py s_T3120_$i.npz M3120$i "hs=.05,nc=50,nmax=1,ximax=3e-2" > M3120$i.log 2>&1; python3 rg.py s_T3120_$i.npz F3120$i "hs=.042,nc=60,nmax=1,ximax=3e-2" > F3120$i.log 2>&1; done
cd ../x; python3 dq.py sol_B2_007.npz .99 L99f .05 "nq=3,res=1.3,nmax=40,amax=14.5,dlim=.6" > L99f.log 2>&1
