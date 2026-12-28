while kill -0 16205 2>/dev/null; do sleep 1; done
cd ../x
python3 ad.py sol_V100_005.npz sol_V100_006.npz V100r125 "res=1.25,nmax=8,dlim=.8,cut=.4,knot=3.,K_max=2.5e5" > V100r125.log 2>&1
