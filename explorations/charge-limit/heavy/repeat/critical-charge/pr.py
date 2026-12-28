# how well do the grids carry the edge field? sixth-degree local interpolation in s of the grid values against the exact sum, and its derivative with the code's own D1
from fc import *
for f in sys.argv[1:]:
    P,u,a,q2,T,q=loadf(f); s=np.linspace(P.s[0]+.01,P.s[-1]-.01,40001); g=lambda s:np.exp(s)*sum(c*np.exp(-p/2*np.log1p(np.exp(2*(s-np.log(b))))) for c,b,p in TERMS)
    ex=g(s) if P.n<0 else np.exp(s-P.n/2*np.log1p(np.exp(2*s))); k=np.clip(np.searchsorted(P.s,s)-3,0,P.ns-7); I=k[:,None]+np.arange(7); X=P.s[I]; Y=P.prof[I]; v=np.zeros_like(s)
    for i in range(7):
        l=np.ones_like(s)
        for j in range(7):
            if j!=i: l*=(s-X[:,j])/(X[:,i]-X[:,j])
        v+=l*Y[:,i]
    e=np.abs(v-ex); h=np.diff(P.s); at=lambda r:h[np.searchsorted(P.s,np.log(r))-1]
    print(f,P.nw,P.ns,'max err r*mu %.1e of peak %.2f at s=%.2f; outside r>1.1: %.1e'%(e.max(),np.abs(ex).max(),s[e.argmax()],e[s>.1].max()),'spacing ln r at .18,.4,1,2,8,64: '+' '.join('%.3f'%at(r) for r in (.18,.4,1,2,8,64)),'direct max diff prof %.1e'%np.abs(P.prof-g(P.s)).max() if P.n<0 else '')
