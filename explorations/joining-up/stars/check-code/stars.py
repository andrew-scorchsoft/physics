"""Matter models and mass-radius-tide curves for the independent check. Own code; the solver is tov.c.
Nuclear side: crust and chiral band from Hebeler et al. 1303.4662 (Tables 5 and 7). Beyond it: layers of constant sound speed squared, 0 to a cap."""
import os,ctypes,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); LIB=os.environ.get('TOVLIB',os.path.join(H,'libtov.so'))
_l=ctypes.CDLL(LIB); D=ctypes.c_double; A=np.ctypeslib.ndpointer(dtype=float,flags='C')
_l.curve.argtypes=[ctypes.c_int,A,A,A,ctypes.c_int,A,D,A,A,A]
_t=[l.split() for l in open(os.path.join(H,'nuclear.txt')) if l[0]!='#']
tab={k:np.array([[float(x) for x in r[1:]] for r in _t if r[0]==k]) for k in('crust','soft','stiff')}
c=tab['crust']; c=c[c[:,2]>1e-8]; keep=[0]
for i in range(1,len(c)):
    if c[i,1]>(3. if c[i,1]<2e-4 else 1.15)*c[keep[-1],1] and c[i,0]!=.00625: keep.append(i)
CR=c[keep]
def curve(p,e,c2,pc,dh=.012):
    p,e,c2,pc=(np.ascontiguousarray(x,float) for x in(p,e,c2,pc)); M,R,L=(np.empty(len(pc)) for _ in range(3)); _l.curve(len(p),p,e,c2,len(pc),pc,dh,M,R,L); return M,R,L
def nuclear(a,nt):
    """a=0 soft edge of the band, a=1 stiff edge, trusted up to nt (units of n0). returns table of p,e ending at nt"""
    s,t=tab['soft'],tab['stiff']; n=s[:,0]; p=np.exp((1-a)*np.log(s[:,1])+a*np.log(t[:,1])); e=(1-a)*s[:,2]+a*t[:,2]
    P=np.concatenate([CR[:,1],p]); E=np.concatenate([CR[:,2],e]); N=np.concatenate([CR[:,0],n])
    if nt<N[-1]: k=N<nt*.9999; pt=np.exp(np.interp(np.log(nt),np.log(N),np.log(P))); et=np.exp(np.interp(np.log(nt),np.log(N),np.log(E))); P=np.append(P[k],pt);E=np.append(E[k],et)
    return P,E
def build(a,nt,w,c2,x=None):
    """after the nuclear end point, layer i spans a factor exp(w_i) in energy density with sound speed squared c2_i; the last goes on for ever.
    x: optional cap on p/e, enforced exactly by following p=x e once reached"""
    P,E=nuclear(a,nt); C=list(np.diff(P)/np.diff(E)); P=list(P);E=list(E); p,e=P[-1],E[-1]
    for i,s in enumerate(c2):
        e2=e*np.exp(w[i]) if i<len(w) else 1e5
        s=max(s,0.); s=0. if s<1e-3 else s
        if x and s>x:
            eq=(p-s*e)/(x-s)            # where the layer meets p = x e
            if eq<e2:
                if eq>e*(1+1e-12): C.append(s); p=p+s*(eq-e); e=eq; P.append(p);E.append(e)
                s=x
        C.append(s); 
        if i<len(c2)-1: p+=s*(e2-e); e=e2; P.append(p);E.append(e)
    if C[-1]<1e-3: C[-1]=1e-3
    return np.array(P),np.array(E),np.array(C)
def stable(P,E,C,npc=44,pmin=4.,pmax=1.5e3,dh=.012):
    """list of stable stretches (M,R,L,pc), by turning points of M(pc): a max with R falling, or a min with R rising, loses a mode; the others regain one"""
    pc=np.geomspace(pmin,pmax,npc); M,R,L=curve(P,E,C,pc,dh); g=np.isfinite(M); n=0; seg=[];cur=[0] if g[0] else []
    for i in range(1,npc):
        if not(g[i] and g[i-1]): 
            if len(cur)>1: seg.append(cur)
            cur=[];break
        up=M[i]>M[i-1]
        if i>1:
            was=M[i-1]>M[i-2]
            if was and not up: n+=1 if R[i]<R[i-1] else -1
            if up and not was: n+=-1 if R[i]<R[i-1] else 1
        n=max(n,0)
        if up and n==0: 
            if not cur: cur=[i-1]
            cur.append(i)
        else:
            if len(cur)>1: seg.append(cur)
            cur=[]
        if n>=2: break
    if len(cur)>1: seg.append(cur)
    return [(M[s],R[s],L[s],pc[s]) for s in seg]
