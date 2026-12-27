from real79 import *
import formal,time
t0=time.time(); hits=[]
base={'1':sm(1,1,0),'5':F5,'5b':F5b,'10':F10,'10b':neg(F10)}
names=['1','5','5b','10','10b']; dims=[1,5,5,10,10]
for m in itertools.product(range(9),range(5),range(4),range(4),range(4)):
    if m[1]<m[2]: continue
    A=m[1]-m[2]+m[3]-m[4]; d=sum(a*b for a,b in zip(m,dims)); I=m[1]+m[2]+3*(m[3]+m[4])
    if d==0 or A==0 or d>48: continue
    a=(m[1]-m[2])-11*(m[3]-m[4]); b=10*(m[3]-m[4])
    if a==0 or Fr(b)-Fr(10*I*A,3*d)!=-Fr(5*a,6): continue
    W=sum((base[k]*c for k,c in zip(names,m)),[])
    r=formal.test(W,11); 
    if r[-1][-1]=='ok': print("all orders<=11",dict((k,c) for k,c in zip(names,m) if c),"n",4*d,"rho",Fr(-a,12),formal.test(W,15)[-2:],flush=True)
print(round(time.time()-t0))
