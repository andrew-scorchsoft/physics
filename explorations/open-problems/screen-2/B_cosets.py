"""Scout B, Q0182: the other homogeneous M6 with G4 flux: quadric, CP3 round and squashed, S2^3, CP2xS2. Run: python -B B_cosets.py (about 1 min)"""
from B_kk import *
SU3F=f
np.set_printoptions(precision=4,suppress=True,linewidth=180)
def so(n,i,j): M=np.zeros((n,n)); M[i,j]=1; M[j,i]=-1; return M
# ---- quadric Q3=SO(5)/(SO(3)xSO(2)): coset pairs (i,3),(i,4)
T=[so(5,i,k) for i in range(3) for k in (3,4)]+[so(5,0,1),so(5,0,2),so(5,1,2),so(5,3,4)]
def so5reps(T,f):
    v5=np.array(T,complex); kinv=np.linalg.inv(-np.einsum('kil,ljk->ij',f,f)) 
    reps={}
    def add(R):
        for c,r in split(R,kinv):
            reps.setdefault((r.shape[1],c),r)
    add(tensor(v5,v5)); 
    ten=[r for (d,c),r in reps.items() if d==10][0]; four=[r for (d,c),r in reps.items() if d==14][0]
    add(tensor(four,v5)); add(tensor(ten,v5)); add(tensor(four,ten)); add(tensor(four,four))
    reps[(5,0)]=v5
    return {k:r for k,r in reps.items() if k[0] in (1,5,10,14,30,35,81,55)}
f=structure(T); reps=so5reps(T,f); C=Cache(f)
print('SO5 reps',list(reps))
g=GeoG(f,[1]*6); print('Q3 Ricci',np.diag(g.ricci()))
R0=g.ricci()[0,0]; w=np.sqrt(2*R0)  # R=(2+2-1)/6 w^2 = w^2/2
sy=make(f,[1]*6,(w,w,w)); print('einstein err',sy.err,'L2',sy.L2)
for k,r in sorted(reps.items()):
    m,inv=spec(sy,C.get(k,r)); print('Q3',k,'inv %.1e'%inv,'im %.1e'%(abs(m.imag).max() if len(m) else 0),m.real[:6])
# ---- CP3 = SO(5)/U(2): J in so(4) acting on 0..3 ; coset: fibre (anti-selfdual pair) + base (i,4)
a=lambda s:[(so(5,0,1)+s*so(5,2,3))/2,(so(5,0,2)-s*so(5,1,3))/2,(so(5,0,3)+s*so(5,1,2))/2]
sd,asd=a(1),a(-1)
base=[so(5,0,4),so(5,1,4),so(5,2,4),so(5,3,4)]
T2=base+[asd[1],asd[2]]+sd+[asd[0]]
f2=structure(T2); C2=Cache(f2)
reps2=so5reps(T2,f2)
def closure(f,a,om):
    """d om for invariant 2-form in frame"""
    O=np.zeros((6,6)); 
    for i in range(3): O[2*i,2*i+1]=om[i]; O[2*i+1,2*i]=-om[i]
    W=O*np.outer(a,a); t=-np.einsum('dab,dc->abc',f[:6,:6,:6],W); d=t+t.transpose(1,2,0)+t.transpose(2,0,1); return abs(d).max(),d
def val(b,sg,su,full=False):
    ric=np.diag(GeoG(f2,[1]*4+[b]*2).ricci()); w2=(6*ric[0]+12*ric[4])/9; u2=(6*ric[0]-w2)/2
    if w2<0 or u2<0: return np.nan
    om=(np.sqrt(w2)*sg[0],np.sqrt(w2)*sg[1],su*np.sqrt(u2))
    if full: return om
    return closure(f2,np.array([1.]*4+[b]*2),om)[0]
from scipy.optimize import minimize_scalar
got=set()
for sg in [(1,1),(1,-1),(-1,1),(-1,-1)]:
  for su in (1,-1):
    bs=np.linspace(.15,3,300); v=np.array([val(b,sg,su) for b in bs])
    for i in range(1,299):
        if np.isfinite(v[i-1:i+2]).all() and v[i]<v[i-1] and v[i]<v[i+1]:
            r=minimize_scalar(lambda b:val(b,sg,su),bounds=(bs[i-1],bs[i+1]),method='bounded',options=dict(xatol=1e-13)); 
            if r.fun<1e-6: got.add((round(r.x,6),sg,su)); print('CP3-type sol b=',r.x,'b^2',r.x**2,'signs',sg,su,'dom',r.fun)
done=set()
for b,sg,su in sorted(got):
    if b in done: continue
    done.add(b)
    b=np.sqrt(round(b*b,6)); om=val(b,sg,su,True); sy=make(f2,[1]*4+[b]*2,om); print('b2',b*b,'einstein err',sy.err,'L2',sy.L2)
    for k,r in sorted(reps2.items()):
        m,inv=spec(sy,C2.get(k,r)); print('CP3',round(b*b,4),k,'inv %.1e'%inv,'im %.1e'%(abs(m.imag).max() if len(m) else 0),m.real[:6])

# --- (S2)^3 : SU(2)^3/U(1)^3
e3=np.zeros((3,3,3))
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]: e3[i,j,k]=1; e3[i,k,j]=-1
F=np.zeros((9,9,9)); idx=[(0,1,6),(2,3,7),(4,5,8)]
for t in idx:
    for i in range(3):
        for j in range(3):
            for k in range(3): F[t[i],t[j],t[k]]=e3[i,j,k]
def su2(l):
    m=np.arange(-l,l+1); Jp=np.diag(np.sqrt(l*(l+1)-m[:-1]*(m[:-1]+1)),-1); Jx=(Jp+Jp.T)/2; Jy=(Jp-Jp.T)/2j; Jz=np.diag(m).astype(complex)
    return np.array([-1j*Jx,-1j*Jy,-1j*Jz])
def rep3(ls):
    ds=[2*l+1 for l in ls]; out=np.zeros((9,np.prod(ds),np.prod(ds)),complex)
    for n,t in enumerate(idx):
        S=su2(ls[n]) 
        for i in range(3):
            M=np.kron(np.kron(S[i] if n==0 else np.eye(ds[0]),S[i] if n==1 else np.eye(ds[1])),S[i] if n==2 else np.eye(ds[2])); out[t[i]]=M
    return out
C=Cache(F); r=rep3([1,1,0]); assert abs(np.einsum('iab,jbc->ijac',r,r)-np.einsum('jab,ibc->ijac',r,r)-np.einsum('kij,kac->ijac',F,r)).max()<1e-12
worst=[]
for u2 in np.linspace(0,1,9):
  for u1 in np.linspace(u2,1,5):
    w=np.array([1.,u1,u2]); Rr=np.array([2*w[1]**2+2*w[2]**2-w[0]**2,2*w[0]**2+2*w[2]**2-w[1]**2,2*w[0]**2+2*w[1]**2-w[2]**2])/6
    if Rr.min()<=1e-3: continue
    a=np.repeat(1/np.sqrt(Rr),2); sy=make(F,a,w); assert sy.err<1e-10,sy.err
    res={}
    for ls in [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(2,0,0),(0,2,0),(0,0,2),(1,1,1),(2,1,0),(1,2,0),(0,1,2)]:
        m,inv=spec(sy,C.get(ls,rep3(ls))); assert inv<1e-8
        if len(m): res[ls]=m.real[0]
    b=min(res,key=res.get); worst.append(res[b]); print('S2^3 w',w.round(3),'worst',b,round(res[b],3))
print('S2^3 max of worst',max(worst))
# --- CP2 x S2 : SU(3)xSU(2)/(U(2)xU(1)).  use paper f8: H=su2{T1,T2,T7}+T8 ; coset T3..T6 + S2
G=np.zeros((11,11,11)); order=[2,3,4,5]; 
new={2:0,3:1,4:2,5:3,0:6,1:7,6:8,7:9}
for a_ in range(8):
    for b_ in range(8):
        for c_ in range(8): G[new[a_],new[b_],new[c_]]=SU3F[a_,b_,c_]
t=(4,5,10)
for i in range(3):
    for j in range(3):
        for k in range(3): G[t[i],t[j],t[k]]=e3[i,j,k]
def rep21(pq,l):
    R=irrep(*pq)[0]; S=su2(l); d1,d2=R.shape[1],2*l+1; out=np.zeros((11,d1*d2,d1*d2),complex)
    for a_ in range(8): out[new[a_]]=np.kron(R[a_],np.eye(d2))
    for i in range(3): out[t[i]]=np.kron(np.eye(d1),S[i])
    return out
C=Cache(G); base=np.diag(GeoG(G,[1]*6).ricci()); print('unit ricci',base)
for sg in (1,):
  bad=0
  for x in np.linspace(0,1.95,14):  # u = x * w
    w=1.;u=x*w; R4=(2*u*u+w*w)/6; R2=(4*w*w-u*u)/6
    if R2<=0: continue
    a=np.array([np.sqrt(base[0]/R4)]*4+[np.sqrt(base[4]/R2)]*2)
    sy=make(G,a,(w,sg*w,u))
    if sy.err>1e-8: print('err',sy.err); break
    res={}; iv=0
    for pq,l in [((0,0),0),((1,1),0),((0,0),1),((1,1),1),((2,2),0),((0,0),2),((3,0),0),((2,2),1),((1,1),2),((3,0),1)]:
        m,inv=spec(sy,C.get((pq,l),rep21(pq,l))); iv=max(iv,inv)
        if len(m): res[pq,l]=m.real[0]
    b=min(res,key=res.get); print('CP2xS2 sg',sg,'u/w',round(x,3),'worst',b,round(res[b],3),'inv %.1e'%iv)
