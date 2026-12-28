f=$(ls s_I112_*.npz | tail -1)
python3 rg.py $f P112 "sec=1,dl=.1,dlmax=.5,lmin=1e-16,amax=45.,hs=.06,nc=40,chm=.5,nmax=40,ximax=1e-2" > P112.log 2>&1
