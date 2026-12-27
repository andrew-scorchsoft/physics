"""Second referee. The boson-pair model of section 9, built as an explicit channel.
Species 2: O, psi_ij, and one spare level. Species 1: modes h_i, g_j. Two-mode bursts are built in Fock space from the state, not from formulas."""
import numpy as np, itertools
def burst(n,phase,cut):                                   # sqrt(1-l^2) sum l^k e^{ik phase}|k,k>,  <a_g a_h> = e^{i phase} sqrt(n(n+1))
    l=np.sqrt(n/(n+1)); s=np.zeros((cut,cut),complex)
    for k in range(cut): s[k,k]=l**k*np.exp(1j*k*phase)*np.sqrt(1-l*l)
    return s
def expect(s):                                            # <a_g a_h>, <g+g>, <h+h>, from the state (rows h, columns g)
    c=len(s); a=np.diag(np.sqrt(np.arange(1,c)),1); aa=np.vdot(s,a@s@a.T); N=np.arange(c)
    return aa,np.sum(abs(s)**2*N).real,np.sum(abs(s)**2*N[:,None]).real
def model(M,r,sign,cut=None,q=None):
    q=q or .5/M**2; p=M*q; n=np.sqrt(.25+r*r/(p*q))-.5; cut=cut or 600; idx={ij:1+a for a,ij in enumerate(itertools.product(range(M),range(M)))}; D=M*M+2
    tot=np.zeros((D,D),complex); Laa={ij:np.zeros((D,D),complex) for ij in idx}; Lh=[np.zeros((D,D),complex) for _ in range(M)]; Lg=[np.zeros((D,D),complex) for _ in range(M)]
    for u in (0,2*np.pi/3,4*np.pi/3):
        aa,ng,nh=expect(burst(n,sign*u,cut))
        for (i,j),a in idx.items():
            v=np.zeros(D,complex); v[0]=np.sqrt(q); v[a]=np.exp(1j*u)*np.sqrt(p); F=np.outer(v,v.conj())/3        # effect |v><v|/3
            tot+=F; Laa[i,j]+=F*aa; Lh[i]+=F*nh; Lg[j]+=F*ng
    return n,q,p,tot,Laa,Lh,Lg,idx
for M in (2,3,4):
    for sign,name in ((-1,"<a_g a_h> = e^{-iu}.. (as the page prints)"),(+1,"<a_g a_h> = e^{+iu}.. (repaired)")):
        n,q,p,tot,Laa,Lh,Lg,idx=model(M,.3,sign)
        ev=np.linalg.eigvalsh(tot); r=[abs(Laa[ij][0,a]) for ij,a in idx.items()]; r2=[abs(Laa[ij][a,0]) for ij,a in idx.items()]
        nO=Lh[0][0,0].real; heat=max(abs(Lh[i][a,a].real-nO) for (i,j),a in idx.items()); others=[Lh[i2][a,a].real-nO for (i,j),a in idx.items() for i2 in range(M) if i2!=i]
        cross=max([abs(Lg[j][a,b]) for (i,j),a in idx.items() for (i2,j2),b in idx.items() if a!=b])
        print(f"M={M} {name}: legal, sum of effects in [{ev[0]:.2f},{ev[-1]:.3f}]; |<O|D(a_g a_h)|psi>| = {min(r):.4f}..{max(r):.4f}; |<psi|D(a_g a_h)|O>| = {max(r2):.4f}; n_h={nO:.4f}, page's {M*q*n:.4f}; own heat {heat:.1e}; cross-cell heat {cross:.1e}; other modes change by {others[0]:+.4f}")
M=3; n,q,p,tot,Laa,Lh,Lg,idx=model(M,.3,1); D=M*M+2; V=np.zeros((D,D)); V[0,0]=V[-1,-1]=1
for (i,j),a in idx.items(): V[idx[(i+1)%M,(j+2)%M],a]=1
print("cyclic shift (i,j)->(i+1,j+2) commutes with the law: ",all(np.allclose(V@Laa[i,j]@V.T,Laa[(i+1)%M,(j+2)%M]) for i,j in idx) and all(np.allclose(V@Lh[i]@V.T,Lh[(i+1)%M]) for i in range(M)))
print("\nA local version: every cell is its own system, and its kicks don't ask about the others (random pushes add up).")
print("Per cell n_ij(1+n_ij+d) >= r^2, so n_h = sum over j grows in proportion to M. Best case per cell: r=0.3, d=0:",round((np.sqrt(1+4*.09)-1)/2,4))
print("   M, page's model n_h, floor for the local version (mean over modes):",[(M,round(float(.3*np.sqrt(M)*np.sqrt((lambda n:n/(n+1))(np.sqrt(.25+.09/(M*(.5/M**2)**2))-.5))),2),round(M*(np.sqrt(1.36)-1)/2,2)) for M in (4,16,64,256,1024)])
