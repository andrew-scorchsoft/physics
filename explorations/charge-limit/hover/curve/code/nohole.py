# background without a hole: H is an ordinary regular point; find a_* where min over axis of sqrt(-gtt)-A_t is zero
from hv import *; from scipy.optimize import minimize_scalar
N=int(sys.argv[1]); zh=float(sys.argv[2])
hv0=gammaL
G=build(0.,N,N,len1=2.5,s4=4.7,kb=2); G.fixa=True; G.R=0.
q=guess(G,3.,muz(zh)); a=3.
def Vmin(G,q):
    best=(9,0)
    for nm in ('T1','T2','N1','N2','E1','E2','Qa','O2','B0_2'):
        e=G.els[nm]; ax=e.edge('S') if nm in('T1','N1','Qa') else e.edge('N'); z=e.ref.zz[ax]; U=q[nm][ax]
        x=e.y if False else e.x; w=bary(x)[1]; V=np.exp(U[:,0])/z-e.ref.w[ax]*U[:,5]
        if nm=='T1': 
            pass
        xx=np.linspace(-1,1,2001); I=interp(x,w,xx); v=I@V; zz=I@z; k=v[1:-1].argmin()+1 if nm!='Qa' else v.argmin()
        if v[k]<best[0]: best=(v[k],zz[k]*zh,nm)
    return best
lst=[]
for at in [float(x) for x in sys.argv[3:]]:
    q,a,z,ok=newton(G,q,at,zh,verbose=0,fixz=True,maxit=30); X=G.xi(q); b=Vmin(G,q); print(at,ok,'Vmin %.8f at z=%.5f %s'%b,'xi %.1e'%max(X.values()),flush=True); lst.append((at,b[0]))
    if not ok: break
l=np.array(lst[-3:]); print('a_* =',np.polyval(np.polyfit(l[:,1],l[:,0],2),0.))
