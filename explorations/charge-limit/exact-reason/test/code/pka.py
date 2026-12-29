# from a track solution near the fold: walk the fold up in a with step h until q_c has dropped twice, then map 7 points around the top
from fc import *
f,tag,res,h,d=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]); nk=opts(sys.argv[6]) if len(sys.argv)>6 else {}
P,u,a,q2=start(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); T=(z['T0'],float(z['T1']) if 'fold_' in f else 0.)
F=[fold_on(P,u,a,q2,T,res,tag,**nk)]; assert F[0]
def go(c,x):
    n=max(1,int(np.ceil(abs(x-c[2])/.004-1e-9))); 
    for r in range(3):
        g=stepa(c,x,tag,res,sub=n*2**r)
        if g: return g
def top(F):
    F=sorted(F,key=lambda c:c[2]); q=np.array([c[5] for c in F]); a=np.array([c[2] for c in F]); k=min(max(q.argmax(),1),len(q)-2); c=np.polyfit(a[k-1:k+2]-a[k],q[k-1:k+2],2); x=-c[1]/2/c[0]; return a[k]+x,np.polyval(c,x)
x=np.round(np.floor(a/h+1e-6)*h+h,8); up=0
while up<2:
    g=go(F[-1],x)
    if g is None: print('walk stopped at',x); break
    up=up+1 if g[5]<F[-1][5] else 0; F.append(g); x=np.round(x+h,8)
    if len(F)>30: break
print('WALK top',top(F),flush=True)
if d>0:
    c=np.round(top(F)[0],3); F=F[:] 
    for y in c+d*np.arange(-3,4)[::-1]:
        s=min(F,key=lambda k:abs(k[2]-y)); g=go(s,np.round(y,8))
        if g: F.append(g)
    print('FINE top',top(F))
for c in sorted(F,key=lambda c:c[2]): print('TABLE %s %g a=%.6f q=%.8f'%(tag,res,c[2],c[5]))
