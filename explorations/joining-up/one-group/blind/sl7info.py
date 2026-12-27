from slnc import *
# non-integer-spin embeddings: smallest n and N0
s=sm(1,1,0)
for name,V in (("SL(5+..): (2,1)1+(1,1)5",lor(1,0,s)+lor(0,0,F5)),("(2,1)1+(1,2)1+5",lor(1,0,s)+lor(0,1,s)+lor(0,0,F5)),("(2,1)1+5+1",lor(1,0,s)+lor(0,0,F5+s))):
    for D in (3,4): print(name,len(V),D,run(V,D,verbose=False), "real type:",run(V,D,verbose=False,complexG=False) if 'bb' in name else '')
V=lor(1,0,s)+lor(0,1,s)+lor(0,0,F5+F5b)
for D in (3,4,5): print("real form candidates n=14 (2,1)+(1,2)+5+5b",D,run(V,D,verbose=False,complexG=False),run(V,D,verbose=False,complexG=False,anom=False))
