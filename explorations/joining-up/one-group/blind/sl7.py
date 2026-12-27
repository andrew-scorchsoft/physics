from slnc import *
s=sm(1,1,0)
print("SL(7,C) V=(2,1)1+(1,1)5  -- half-integer-spin gauge bosons")
V=lor(1,0,s)+lor(0,0,F5)
for D in (1,2,3): print(D,run(V,D))
