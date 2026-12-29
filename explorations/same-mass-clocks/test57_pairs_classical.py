"""P57 Part C, medium 1: classical, finite temperature, exact sums (no sampling). D259, independent tester.
Four square plaquettes stacked along z, two each side of the mirror plane z=0. Each site holds a five-state flow field
u in {0,+x,-x,+y,-y} (h_0i=u_i) and a sign phi=+-1 (h_00=phi). In a layer: any real even couplings. Between layers:
energy -k1 u.u' -k2 phi phi' -k3 (phi u).(phi'u') -k4 u^2 u'^2 with k>=0, which is reflection positive.
Body: ring current of strength J round the plaquette (spin along z) and mass m on phi, in the inner, outer or both layers.
usage: test57_pairs_classical.py [seed] [nsets] [nomix]   nomix sets k3=0, so h_0i never multiplies phi between layers"""
import sys,numpy as np
np.set_printoptions(legacy="1.25",precision=4)
seed=int(sys.argv[1]) if len(sys.argv)>1 else 25931; N=int(sys.argv[2]) if len(sys.argv)>2 else 300
rng=np.random.default_rng(seed)
U=np.array([(0,0),(1,0),(-1,0),(0,1),(0,-1)]*2,float); P=np.repeat([1.,-1.],5); q=10; n2=(U**2).sum(1)
UU=U@U.T; PP=np.outer(P,P); NN=np.outer(n2,n2)
idx=np.indices((q,)*4).reshape(4,-1)                    # layer states, sites at (+,+),(-,+),(-,-),(+,-)
tan=np.array([(-1,1),(-1,-1),(1,-1),(1,1)])/np.sqrt(2)  # unit tangents, anticlockwise
circ=sum(U[idx[s]]@tan[s] for s in range(4)); mass=sum(P[idx[s]] for s in range(4))
nn=[(0,1),(1,2),(2,3),(3,0)]
occ=sum(n2[i] for i in idx); po=sum((P*n2)[i] for i in idx)
def pair(M): return sum(M[idx[s],idx[t]] for s,t in nn)
S=[pair(UU),pair(PP),pair(UU*PP),pair(NN)]
def apply(K,v):
    v=v.reshape((q,)*4)
    for _ in range(4): v=np.tensordot(v,K,(0,0))
    return v.ravel()
def model(sign=1.):
    g=rng.choice([.3,1,3],4)*rng.uniform(0,1,4)*(rng.random(4)<.75)
    if 'nomix' in sys.argv: g[2]=0; g[0]=g[0] or 1.
    if g[0]+g[2]==0: g[2]=1.
    K=np.exp(sign*(g[0]*UU+g[1]*PP+g[2]*UU*PP+g[3]*NN))
    c=rng.normal(0,[1.5,1.,1.5,.8]); lam,ka,e=rng.normal(0,[1.5,1.5,1.5])
    E0=-(c[0]*S[0]+c[1]*S[1]+c[2]*S[2]+c[3]*S[3])+lam*occ+ka*po-e*mass
    return K,E0,(g,c,lam,ka,e)
def half(K,E0,B,s):                                     # state of a half medium with body B=(J,m,place) and spin sign s
    J,m,pl=B; src=s*J*circ+m*mass
    lo=-E0+(src if pl in(0,2) else 0); li=-E0+(src if pl in(1,2) else 0)
    a,b=lo.max(),li.max(); v=apply(K,np.exp(lo-a)); w=v.max(); v=v/w*np.exp(li-b); z=v.max()
    return v/z,a+b+np.log(w)+np.log(z)
def D(K,E0,A,B):
    L={s:half(K,E0,A,s) for s in(1,-1)}; R={t:(L[t] if B is A else half(K,E0,B,t)) for t in(1,-1)}
    KR={t:apply(K,R[t][0]) for t in R}
    F={(s,t):-(np.log(L[s][0]@KR[t])+L[s][1]+R[t][1]) for s in L for t in R}
    return F[1,-1]-.5*(F[1,1]+F[-1,-1]), abs(F[1,1]-F[-1,-1])
def body(): return (10**rng.uniform(-1.,1.5),10**rng.uniform(-1.,1.),int(rng.integers(3)))
def run(sign,N):
    like=[];un=[];ratio=[];sym=0;ex=None
    for _ in range(N):
        K,E0,par=model(sign); A,B=body(),body()
        d,e=D(K,E0,A,A); like.append(d); sym=max(sym,e)
        small=(A[0]*.01,)+A[1:]; ds,_=D(K,E0,small,small); ratio.append(d/(1e4*ds) if ds>1e-11 else np.nan)
        f,_=D(K,E0,A,B); un.append(f)
        if ex is None or f<ex[0]: ex=(f,d,D(K,E0,B,B)[0],A,B,par)
    return np.array(like),np.array(un),np.array(ratio),sym,ex
if __name__=='__main__':
    # check of the layer sums against an explicit sum over all 10^8 states of two layers
    K,E0,_=model(); A,B=(1.3,.7,1),(.6,.2,1); w=[np.exp(-E0+s*A[0]*circ+A[1]*mass) for s in(1,-1)]
    pw=q**np.arange(3,-1,-1); dig=idx.T; z=[0,0]
    for i0 in range(0,len(circ),500):
        M=np.ones((500,len(circ)))
        for s in range(4): M*=K[np.ix_(dig[i0:i0+500,s],dig[:,s])]
        for t in(0,1): z[t]+=w[0][i0:i0+500]@M@w[t]
    y=[w[0]@apply(K,w[t]) for t in(0,1)]; print('brute force / layer sum - 1:',[f'{a/b-1:.1e}' for a,b in zip(z,y)])
    l,u,r,sy,ex=run(1.,N)
    print(f'seed {seed}: LIKE pairs {N}, min D={l.min():.3e}, violations below -1e-10: {(l<-1e-10).sum()}, D>1e-10: {(l>1e-10).sum()}, max D {l.max():.3g}; F(++)-F(--) {sy:.1e}')
    ok=r==r; print(f'response compared with linear (J/100): resolved {ok.sum()}, below half of linear {(r[ok]<.5).sum()}, above twice {(r[ok]>2).sum()}')
    print(f'UNLIKE pairs with Einstein sign: {(u<-1e-10).sum()} of {N}; most negative {u.min():.3g}')
    print('example: unlike D, AA D, BB D, A(J,m,place), B, (k; in-layer; lam,kappa,e):',ex)
    l,u,r,sy,ex=run(-1.,60); print(f'CONTROL, interlayer sign reversed (not reflection positive): like violations {(l<-1e-10).sum()} of 60, min {l.min():.3g}')
