# Reduce SWY (4.8) literally with App A Gamma matrices and C10 = C4 x C6 (C6 = -i), read off c_ll,c_tt,c_a, test SUSY.
from susy import *
g=[np.block([[0*one,sig[m]],[sigb[m],0*one]]) for m in range(4)]; g5=np.diag([1,1,-1,-1]).astype(complex)
G6=[np.block([[np.zeros((4,4)),Sig[a]],[Sigb[a],np.zeros((4,4))]]) for a in range(6)]
C4=np.zeros((4,4),complex); C4[:2,:2]=-eu; C4[2:,2:]=-ed
C6=np.block([[np.zeros((4,4)),-1j*np.eye(4)],[-1j*np.eye(4),np.zeros((4,4))]])
C10=np.kron(C4,C6); GM=[np.kron(x,np.eye(8)) for x in g]+[np.kron(g5,x) for x in G6]
for M in GM: assert np.allclose(M@M,np.eye(32))
ok=[np.allclose((C10@M).T,C10@M) for M in GM]; print('C Gamma^M symmetric for all M:',ok)
idx=lambda s4,s6:4*0+s4*8+s6
def emb(la,th,sl):
    # 32-spinor with th_al^A in (L, upper A), la^ad_A in (R, lower A); la^ad = sl eps^{ab} la_b
    P=np.zeros((32,)+la.shape[2:],complex); lu=sl*np.einsum('ab,bAij->aAij',ed,la)
    for a in range(2):
        for A in range(4): P[8*a+4+A]=th[a,A]; P[8*(2+a)+A]=lu[a,A]
    return P
def T10(x,a,f,g_,sl,which):
    F=emb(f['la'],f['th'],sl);Gx=emb(g_['la'],g_['th'],sl)
    X=[np.sqrt(2/C)*q for q in a]+[2*np.sqrt(2)*q for q in x]; r=0
    for M in range(10):
        cg=C10@GM[M] if which==0 else GM[M]@np.linalg.inv(C10)
        c_=np.array([X[M]@q-q@X[M] for q in Gx]); r+=np.einsum('pq,pij,qji',cg,F,c_)
    return -C/(2*np.sqrt(2))*r
for which in (0,1):
  for sl in (1,-1):
    rows=[];rhs=[]
    for _ in range(12):
        B=setup(2,1); f=rf(2,1);h=rf(2,1); ft=dict(f);ht=dict(h)
        # tilde theta = theta/sqrt C , tilde lambda = lambda
        ft['th']=f['th']/np.sqrt(C); ht['th']=h['th']/np.sqrt(C)
        # compare graded-symmetrised forms  T(f,h)-T(h,f)
        val=T10(B['x'],B['a'],ft,ht,sl,which)-T10(B['x'],B['a'],ht,ft,sl,which)
        r=[]
        for i in range(3):
            c=[0]*6;c[i]=1;r.append(Y(B,f,h,c,1,1,1)-Y(B,h,f,c,1,1,1))
        rows.append(r);rhs.append(val)
    sol,res,_,_=np.linalg.lstsq(np.array(rows),np.array(rhs),rcond=None)
    print('form',which,'lambda-raise sign',sl,'c_ll,c_tt,c_a =',np.round(sol,5),'(C=%.1f; printed (4.11): -C,-1,-1)'%C,'resid',np.linalg.norm(np.array(rows)@sol-rhs))
    for kap in (1,-1):
        for sw in (1,-1):
            for s1 in (1,-1):
                r=test((*sol,-2j,1j*s1,1j),kap,(1,1,sw)); 
                if r[0]<1e-9: print('    SUSY with printed c_m=-2i, c1=%s*i, c2=i, kappa=%d, wbar sign=%d : %.1e'%(s1,kap,sw,r[0]))
# extra: other k,N and k=1
C_=C
for k,N in ((1,1),(2,2),(3,1)):
    good=test((-1j*C*-1,-1j*-1,-1j*-1,-2j,1j,1j),-1,(1,1,-1),k=k,N=N,n1=25,n3=12)
    good2=test((-1j*C,-1j,-1j,-2j,1j,1j),-1,(1,1,1),k=k,N=N,n1=25,n3=12)
    pr=min(test((-C,-1,-1,-2j,1j,1j),kp,(a,b,c),k=k,N=N,n1=25,n3=12)[0] for kp in (1,-1) for a in (1,-1) for b in (1,-1) for c in (1,-1))
    print('k,N',k,N,'i-corrected:',good[0],good2[0],' printed best over all signs:',pr)
