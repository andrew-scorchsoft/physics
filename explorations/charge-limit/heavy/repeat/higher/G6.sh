while kill -0 30903 2>/dev/null; do sleep 1; done
cd ../x
for q in 1.20 1.16 1.12; do python3 run.py O8_$q 8 $q "res=.8,nmax=14,amax=9.6,dlim=.8,cut=.4,knot=3.,K_max=2e5,av=[5.,5.5,6.,6.5]" > O8_$q.log 2>&1; done
