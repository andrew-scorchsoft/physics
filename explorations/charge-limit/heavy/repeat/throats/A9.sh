while kill -0 21589 2>/dev/null; do sleep 1; done
cd ../x
for q in 1.01 1.005; do python3 run.py F10_$q 10 $q "res=.8,nmax=14,amax=7.5,dlim=.8,cut=.4,knot=3.,K_max=2e5,av=[6.,6.5,7.]" > F10_$q.log 2>&1; done
