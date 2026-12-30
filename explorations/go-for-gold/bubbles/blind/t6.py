# adversarial walks. A: start M indefinite, maximise min_x mu while M stays indefinite. B: start M>=0, push lam -> 0-/below with charges, h, positions moving
import sys,time,pickle
from gen2 import *
seed=int(sys.argv[1]); rng=np.random.default_rng(seed); t0=time.time(); A=[];B=[];cross=0
def ok(typ,h,G):
    t=T(h,h)
    if not(t[0,0]>0 and np.linalg.det(t)>1e-10*np.linalg.norm(h)**4): return False
    return all(T(g,g)[0,0]>0 and I4(g)>1e-10*np.linalg.norm(g)**4 for g,q in zip(G,typ) if q=='B')
def move(typ,h,G,X,s,rng):
    G2=[]
    for g,q in zip(G,typ):
        if q=='B': G2.append(g+s*np.linalg.norm(g)*rng.normal(size=(2,4))/3)
        else:
            a,b=np.linalg.svd(g)[0][:,0],None; w=a@g; al,be=np.arctan2(w[1],w[0]),np.arctan2(w[3],w[2]); m=np.hypot(w[0],w[1])*np.exp(s*rng.normal()); c=np.arctan2(a[1],a[0])
            c,al,be=np.array([c,al,be])+s*rng.normal(size=3); G2.append(np.outer([np.cos(c),np.sin(c)],[np.cos(al),np.sin(al),np.cos(be),np.sin(be)])*m)
    G2=np.array(G2); X2=X+s*rng.normal(size=X.shape)*np.linalg.norm(X[0]-X[1])/2; hp,N=affine(G2,X2)
    h2=h+s*np.linalg.norm(h)*rng.normal(size=(2,4))/3; z=N@(h2.ravel()-hp); return (hp+z@N).reshape(2,4),G2,X2
L=lambda typ,h,G,X: normM(Mmat(h,G,X,frames(G,typ)))
while time.time()-t0<float(sys.argv[2]):
    goal='AB'[int(rng.integers(2))]; n=int(rng.integers(2,5)); kind=rng.choice(['B','D','M']); s=sample2(rng,n,kind,str(rng.choice(['opt','scal'])) if n>2 else 'opt')
    if s is None: continue
    typ,h,G,X=s; l=L(*s)
    if (l>0)!=(goal=='B'): continue
    st=.1; t1=time.time()
    if goal=='A':
        m=minmu(h,G,X,False)[0]
        for k in range(150):
            h2,G2,X2=move(typ,h,G,X,st,rng)
            if not ok(typ,h2,G2): st*=.93; continue
            l2=L(typ,h2,G2,X2)
            if l2>=0: cross+=1; continue
            m2=minmu(h2,G2,X2,False)[0]
            if m2>m: h,G,X,m,l=h2,G2,X2,m2,l2; st*=1.3
            else: st*=.93
            if m>1e-9: break
        m=minmu(h,G,X)[0]; A.append((typ,h,G,X,l,m))
    else:
        for k in range(1500):
            h2,G2,X2=move(typ,h,G,X,st,rng)
            if not ok(typ,h2,G2): st*=.93; continue
            l2=L(typ,h2,G2,X2)
            if l2<l: h,G,X,l=h2,G2,X2,l2; st*=1.3
            else: st*=.93
            if l<0: break
        B.append((typ,h,G,X,l,minmu(h,G,X)[0]))
pickle.dump((A,B,cross),open(f'adv{seed}.pkl','wb'))
