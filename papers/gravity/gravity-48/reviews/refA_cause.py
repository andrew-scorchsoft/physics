"""Independent check D: does the sign of p_4 decide the answer?
Unknowns: products g_a g_b (a,b=1,2,3) of parity-even graviton couplings, a2^2 with
a3=2a2 (massive exchange), and fully symmetric contact terms with <=2 derivatives.
Demand: no growth beyond s^2 at fixed t in any even amplitude, AND contact terms lie
in the span of the 201 structures with the notebook's p_4 / the correct p_4.
Compare with the notebook's printed output."""
import numpy as np, itertools, refA_rank as rk
eta=np.diag([-1.,1,1,1]); d=lambda a,b:np.einsum('...i,ij,...j->...',a,eta,b)
zz=np.exp(2j*np.pi*np.arange(5)/5); IDX=np.array(list(itertools.product(range(5),repeat=4)))
EVEN=(IDX.sum(1)%2==0)
def kin(s,t):
    s=complex(s); rs,rp=np.sqrt(s),np.sqrt(s-4); E,p=rs/2,rp/2
    c=1+2*t/(s-4); sn=2*np.sqrt(-t+0j)/rp*np.sqrt(1+t/(s-4)); P=[];e=[]
    for n,(a,b) in enumerate([(1,0),(-1,0),(c,sn),(-c,-sn)]):
        P.append(np.array([E,p*b,0,p*a])); I=1j/np.sqrt(2)
        V=[I*np.array([p,E*b+g*1j*a,0,E*a-g*1j*b]) for g in (1,-1)]+[np.array([0,0,1,0j])]
        e.append(np.array([rk.nullvec(V,z) for z in zz])[IDX[:,n]])
    return P,e
def comps(y):              # polynomial in z1..z4 -> 625 transversity components
    f=np.fft.fftn(y.reshape(5,5,5,5,-1),axes=(0,1,2,3))/625
    return f.reshape(625,-1)[EVEN]
PERM=list(itertools.permutations(range(4)))
def contacts(P,e):
    q=[P[0],P[1],-P[2],-P[3]]; A=[[d(e[i],q[j]) for j in range(4)] for i in range(4)]; B=[[d(e[i],e[j]) for j in range(4)] for i in range(4)]
    S=[[d(q[i],q[j]) for j in range(4)] for i in range(4)]; out=[]
    cyc=lambda p:B[p[0]][p[1]]*B[p[1]][p[2]]*B[p[2]][p[3]]*B[p[3]][p[0]]; sq=lambda p:B[p[0]][p[1]]**2*B[p[2]][p[3]]**2
    F=[cyc,sq,lambda p:S[p[0]][p[1]]*cyc(p),lambda p:S[p[0]][p[2]]*cyc(p),lambda p:S[p[0]][p[1]]*sq(p),lambda p:S[p[0]][p[2]]*sq(p)]
    # two momenta on e0,e1 (chain e0-e2-e3-e1 ; e0-e1,e2-e3^2 ; e0-e2^.. ) or both on e0
    for x in range(4):
        for y in range(4):
            if x!=0 and y!=1:
                F.append(lambda p,x=x,y=y:A[p[0]][p[x]]*A[p[1]][p[y]]*B[p[0]][p[2]]*B[p[2]][p[3]]*B[p[3]][p[1]])
                F.append(lambda p,x=x,y=y:A[p[0]][p[x]]*A[p[1]][p[y]]*B[p[0]][p[1]]*B[p[2]][p[3]]**2)
            if x and y: F.append(lambda p,x=x,y=y:A[p[0]][p[x]]*A[p[0]][p[y]]*B[p[1]][p[2]]*B[p[2]][p[3]]*B[p[3]][p[1]])
    return np.stack([sum(f(p) for p in PERM) for f in F],-1)
def exch(P,e):
    q=[P[0],P[1],-P[2],-P[3]]; o=np.zeros((625,7),complex)
    for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        def pc(i,j): 
            a=d(e[i],e[j])[:,None]*(q[i]-q[j])/2; v=d(e[i],q[j])[:,None]*e[j]-d(e[j],q[i])[:,None]*e[i]; return [(a,a),(a,v),(v,v)]
        X,Y=pc(i,j),pc(k,l); Q=q[i]+q[j]; Q2=d(Q,Q)
        def c(U,W,f): return (d(U[0],W[0])*d(U[1],W[1])+d(U[0],W[1])*d(U[1],W[0]))/2-f*d(*U)*d(*W)
        n=0
        for a in range(3):
            for b in range(a,3): o[:,n]+=(c(X[a],Y[b],.5)+(c(X[b],Y[a],.5) if a!=b else 0))/Q2; n+=1
        J=X[0][0]+X[1][1]; K=Y[0][0]+Y[1][1]; o[:,6]+=c((J,J),(K,K),1/3)/(Q2+1)
    return o
if __name__=='__main__':
    n,R=16,60.; rows=[]
    for t in (-.7,-3.1,-8.):
        acc=0
        for k in range(n):
            s=R*np.exp(2j*np.pi*(k+.5)/n); P,e=kin(s,t); M=comps(np.hstack([contacts(P,e),exch(P,e)]))
            acc=acc+np.stack([M*(s/R)**-N for N in range(3,8)])/n
        rows.append(acc.reshape(-1,M.shape[1]))
    G=np.vstack(rows); nc=G.shape[1]-7; sc=abs(G).max(0); sc[sc<1e-9*sc.max()]=1; G=G/sc
    pts=[(7.3,-1.9),(23.,-5.),(11.,-3.3)]
    for sg,name in ((0,'growth only, any <=2-derivative contact term'),(-1,'structures with incoming p4'),(1,"structures with the notebook's p4")):
        A=[G]
        if sg:
            for s,t in pts:
                P,e=kin(s,t); Q=rk.onb(comps(rk.structures(rk.values(P,e,sg)).T).T); C=comps(contacts(P,e))/sc[:nc]
                A.append(np.hstack([C-Q.T@(Q.conj()@C),np.zeros((len(C),7))])*1e2)
        A=np.vstack(A); u,S,v=np.linalg.svd(A,full_matrices=False); N=(v[S<1e-10*S[0]].conj()/sc)[:,nc:]
        u,S2,w=np.linalg.svd(N); w=w[:(S2>1e-7*S2[0]).sum()]
        r=0
        for c in range(7):
            if r==len(w): break
            j=r+abs(w[r:,c]).argmax()
            if abs(w[j,c])<1e-6: continue
            w[[r,j]]=w[[j,r]]; w[r]/=w[r,c]
            for q in range(len(w)):
                if q!=r: w[q]=w[q]-w[r]*w[q,c]
            r+=1
        print(name,'\n  allowed (G11,G12,G13,G22,G23,G33,a2^2):'); print(np.round(w.real,5)+0., 'max imag',f'{abs(w.imag).max():.0e}')
