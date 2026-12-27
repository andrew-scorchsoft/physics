from slnc import *
# SL(32,C), V=(2,1)16 -> N=1 without anomaly; SL(64,R) V=(2,1)16+(1,2)16bar
W=FAM+sm(1,1,0)
print("SL(32,C) D=1 no anomaly",run(lor(1,0,W),1,anom=False))
V=lor(1,0,W)+lor(0,1,neg(W))
print("SL(64,R) no anomaly",run(V,1,anom=False,complexG=False))
print("SL(64,R) D=2 anomaly",run(V,2,complexG=False))
print("SL(64,C) D=2 anomaly",run(V,2))
