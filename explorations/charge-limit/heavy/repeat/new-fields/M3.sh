# a rougher grid as well, to see the trend; small enough to run beside the others
for i in B6_005 B6_009 B6_012 B6_014 B6_017 B12_010 B12_011 B12_013 B12_014 B12_016; do python3 rg.py s_$i.npz L$i "hs=.075,nc=32,nmax=0,ximax=1e-2" > L$i.log 2>&1; done
