from hair import *
# cont.py file ny nt al A hmax amax nmax newname [newrq] [n]
f,ny,nt,al,A,hmax,amax,nmax,name=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8]),sys.argv[9]
n=float(sys.argv[11]) if len(sys.argv)>11 else 8.
d=pickle.load(open(f,'rb')); prof=lambda R:(1+R*R)**(-n/2)
g=G3(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=prof); g.prof=prof; g.par=(.6,.2,A); g.setref(d.get('Ur')); b=Branch(g,d['U'],d['a'],name); b.tan=d['tan']
Ax=g.ax(b.U)[1:-1]; y=g.y[1:-1]; P=np.abs(Ax[:,6]); hw=np.ptp(y[P>.5*P.max()])/2
assert b.regrid(y[P.argmax()],hw,A,ny,nt,al),'regrid'
b.g.par=(y[P.argmax()],hw,A)
if len(sys.argv)>10 and sys.argv[10]!='0':
    q1=float(sys.argv[10])*d['De']; b.g.q=q1; r=b.g.newton(b.U,b.a); assert r is not None; b.U=r[0]
b.tangent(); b.rec('restart'); print(follow(b,h=.3,hmax=hmax,amax=amax,nmax=nmax,tmax=5000))
