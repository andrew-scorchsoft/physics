import sys;from shoot import *
L=Lib('libd2.so');D,x=float(sys.argv[1]),sys.argv[2];p1,p2,n,u1,u2,m=[float(v) for v in sys.argv[3:9]];L.setp(D,x,1e-11)
us=np.linspace(u1,u2,int(m));ps=np.linspace(p1,p2,int(n));show([[L.cls(p,u*D) for u in us] for p in ps],ps)
