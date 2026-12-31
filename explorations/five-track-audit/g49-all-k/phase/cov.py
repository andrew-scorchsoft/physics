# float check of covariant reduction; own gammas from (A.2),(A.5),(A.12),(A.13)
import numpy as np, itertools
from act import eta,etab
e=lambda a:np.array(a,dtype=complex)
tau=[e([[0,1],[1,0]]),e([[0,-1j],[1j,0]]),e([[1,0],[0,-1]])]
sg=[1j*t for t in tau]+[np.eye(2)]; sgb=[-1j*t for t in tau]+[np.eye(2)]
g4=[np.block([[np.zeros((2,2)),sg[m]],[sgb[m],np.zeros((2,2))]]) for m in range(4)]
E=e(eta.astype(int));Eb=e(etab.astype(int))
S=[E[a] for a in range(3)]+[1j*Eb[a] for a in range(3)]; Sb=[-E[a] for a in range(3)]+[1j*Eb[a] for a in range(3)]
Z=np.zeros((4,4)); g6=[np.block([[Z,S[a]],[Sb[a],Z]]) for a in range(6)]
g5n=-g4[0]@g4[1]@g4[2]@g4[3]        # notebook
print("notebook g5 diag",np.diag(g5n).real)
for nm,g0 in(("g0=g4 (Euclid literal)",g4[3]),("g0=+i g4",1j*g4[3]),("g0=-i g4",-1j*g4[3])):
    g5=-1j*g0@g4[0]@g4[1]@g4[2]; print("(A.1)",nm,"g0^2=",(g0@g0)[0,0].round(3),"g5=",np.diag(g5).round(3))
eu=e([[0,1],[-1,0]]); ed=-eu
C4=np.block([[-eu,np.zeros((2,2))],[np.zeros((2,2)),-ed]]); C6=np.block([[Z,-1j*np.eye(4)],[-1j*np.eye(4),Z]]); C=np.kron(C4,C6)
G=[np.kron(g4[m],np.eye(8)) for m in range(4)]+[np.kron(g5n,g6[a]) for a in range(6)]
print("C G C^-1=-G^T:",all(np.allclose(C@g@np.linalg.inv(C),-g.T) for g in G))
# index sets within kron(4,8): dirac d*8+n; th_al^A: d=al, n=4+A ; lam^ad_A : d=2+ad, n=A  (16bar)   ; other: psi_{al A}: d=al,n=A ; psi^{ad A}: d=2+ad,n=4+A (16)
th=[al*8+4+A for al in(0,1) for A in range(4)]; la=[(2+d)*8+A for d in(0,1) for A in range(4)]
th2=[al*8+A for al in(0,1) for A in range(4)]; la2=[(2+d)*8+4+A for d in(0,1) for A in range(4)]
def coeffs(B,th,la,flip=False):
    s1,s2=(Sb,S) if not flip else (S,Sb)   # lam lam: Sigbar ; th th: Sig
    out=[]
    for a in range(6):
        L=B[4+a][np.ix_(la,la)]; T=B[4+a][np.ix_(th,th)]
        kL=np.kron(ed,s1[a]); kT=np.kron(eu,s2[a]); i=np.unravel_index(abs(kL).argmax(),kL.shape); j=np.unravel_index(abs(kT).argmax(),kT.shape)
        c1=L[i]/kL[i]; c2=T[j]/kT[j]; assert np.allclose(L,c1*kL) and np.allclose(T,c2*kT); out.append((c1,c2))
    assert all(np.allclose(o,out[0]) for o in out)
    cs=[]
    for m in range(4):
        X=B[m][np.ix_(th,la)]-B[m][np.ix_(la,th)].T*1   # antisym? check below
        k=np.kron(eu@sg[m],np.eye(4)); M=B[m][np.ix_(th,la)]; N=B[m][np.ix_(la,th)].T; j=np.unravel_index(abs(k).argmax(),k.shape)
        assert np.allclose(M,N) or np.allclose(M,-N); assert np.allclose(M,M[j]/k[j]*k); cs.append((M[j]/k[j],"sym" if np.allclose(M,N) else "anti"))
    c1,c2=out[0]; c3=2*cs[0][0]
    return c1,c2,c3,[c[0] for c in cs],"c1c2/(c3/2)^2=",(c1*c2/(c3/2)**2).round(6)
print("embedding I  : Psi^T C G Psi on (th_al^A, lam^ad_A):",coeffs([C@g for g in G],th,la))
print("embedding I' : same on conjugate 16 (Sigma<->Sigmabar):",coeffs([C@g for g in G],th2,la2,True))
Ci=np.linalg.inv(C)
# embedding II: th^{cal A} (G)_A^{B.} C^{-1}: row index carries upper comps (th^{al A}, lam_{ad A}) in slots (al,A low),(ad up,A up)
def coeffsII():
    B=[g@Ci for g in G]; 
    # components th^{al A}, lam_{ad A}; convert to th_al, lam^ad: th^al=s eu th_al ; lam_ad=t ed lam^ad
    res=[]
    for s in(1,-1):
        for t in(1,-1):
            R=np.zeros((32,32),complex)
            for A in range(4):
                for x in(0,1):
                    for y in(0,1):
                        R[x*8+A,y*8+4+A]=s*eu[x,y]; R[(2+x)*8+4+A,(2+y)*8+A]=t*ed[x,y]
            res.append(((s,t),)+coeffs([R.T@b@R for b in B],th,la))
    return res
for r in coeffsII(): print("embedding II : th^A G C^-1 th, raising",r)
# quadratic form of a single constant X:  det of 16x16 block
def form(c1,c2,c3h,lab):
    rng=np.random.default_rng(1); 
    def D(x):
        M=np.zeros((16,16),complex)
        M[:8,:8]=sum(x[4+a]*c2*np.kron(eu,S[a]) for a in range(6)); M[8:,8:]=sum(x[4+a]*c1*np.kron(ed,Sb[a]) for a in range(6))
        X=sum(x[m]*c3h*np.kron(eu@sg[m],np.eye(4)) for m in range(4)); M[:8,8:]=X; M[8:,:8]=X.T; return np.linalg.det(M)
    x=rng.normal(size=10); a2=(x[:4]**2).sum(); c=(x[4:]**2).sum(); d=D(x); print(lab,"det/(chi2+a2)^8=",(d/(c+a2)**8).round(6)," det/(chi2-a2)^8=",(d/(c-a2)**8).round(6))
# literal (4.11) with C=1 rescaled: c1=t/1*..., c2=s, c3=s; canonical a normalisation -> c3h=s/2*2/2...
for s,t in((1,1),(1,-1)):
    # S_adj/C in X-tilde normalisation: c1=t, c2=s, c3(total)=2s  => half=s   (units chi=X/2sqrt2, a=sqrt(C/2)X)
    form(t,s,s,"literal (4.11), raising (s,t)=(%d,%d):"%(s,t))
