"""Restricted contact and growth test for arXiv:2311.00022, using all_computations.nb.
The massive exchange in eh() uses the conserved current. The notebook's extra
longitudinal term shifts contacts through six derivatives. See regge-audit/
before interpreting the imaginary solution. With scales stripped the raw g's
map to (2*g1,2*g2,g3) in Table 2.
The notebook symmetrises its contact terms with rules (tr12, tr13, ...) that hold when all four momenta are incoming. It then evaluates
e_i.p_4 with p4a, the physical outgoing momentum, without the minus sign. Here sg=+1 is "as coded" and sg=-1 is the corrected sign.
This is our own port of those rules to Python. We haven't rerun the Mathematica. A full run takes about four minutes."""
import sys,numpy as np,itertools
from functools import reduce
from regge import eta,kin,vert,contacts,exchange
def parts(p1,p2,e1,e2):
    """notebook's aux1s: list of matrices for g1,g2,g3 (index up)"""
    q=p1+p2;r=lambda p,e:np.einsum('...a,...ab->...b',p@eta,e);o=lambda a,b:np.einsum('...a,...b->...ab',a,b);tr=lambda a,b:np.einsum('...ab,...ba->...',a@eta,b@eta)[...,None,None]
    ct=lambda q,e:np.einsum('...a,...ab,...b->...',q@eta,e,q@eta)[...,None,None]
    v=np.einsum('...a,...ab,...bc->...c',p2@eta,e1@eta,e2)-np.einsum('...a,...ab,...bc->...c',p1@eta,e2@eta,e1)
    return [tr(e1,e2)*(o(p1,p1)+o(p2,p2)), o(p1,v)-o(p2,v), ct(q,e2)*e1+ct(q,e1)*e2-o(r(p2,e1),r(p1,e2))-o(r(p1,e2),r(p2,e1))]
PAIR=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def ex(P,E):
    out=[0]*6
    for i,j,k,l in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        A=parts(P[i],P[j],E[i],E[j]);B=parts(P[k],P[l],E[k],E[l]);q=P[i]+P[j];q2=np.einsum('...a,...a',q,q@eta)
        c=lambda a,b:(np.einsum('...ab,...ab->...',(eta@a@eta),(b+np.swapaxes(b,-1,-2))/2)-.5*np.einsum('...ab,ab->...',a,eta)*np.einsum('...ab,ab->...',b,eta))/q2
        for n,(a,b) in enumerate(PAIR): out[n]=out[n]+c(A[a],B[b])+(c(A[b],B[a]) if a!=b else 0)
    return np.array(out)
hel=list(itertools.product(range(-2,3),repeat=4));n=16;R=60.;th=2*np.pi*(np.arange(n)+.5)/n;s=2+R*np.exp(1j*th)
def tens(s,t,sig):
    r=np.sqrt(s+0j);S=np.sqrt(s-4+0j);e=r/2;p=S/2;c=1+2*t/(s-4);sn=2*sig/(r*(s-4))
    cs=[(1,0),(-1,0),(c,sn),(-c,-sn)];P=[np.array([e,p*b,0,p*a]) for a,b in cs]
    def pol(a,b,sg):  # sg=+1/-1 ; explicit I->conj handled by flag
        return lambda I:I/2**.5*np.array([p,e*b+sg*I*a,0,e*a-sg*I*b])
    out=[]
    for n,(a,b) in enumerate(cs):
        I=1j if n<2 else -1j;v={1:pol(a,b,1)(I),-1:pol(a,b,-1)(I),0:np.array([0,0,1.,0])+0j};O=lambda x,y:np.outer(v[x],v[y])
        out.append({2:O(1,1),-2:O(-1,-1),1:(O(1,0)+O(0,1))/2**.5,-1:(O(-1,0)+O(0,-1))/2**.5,0:(O(1,-1)+O(-1,1)+2*O(0,0))/6**.5})
    return P,out
HE=[h for h in hel if sum(h)%2==0]
T=lambda d:np.array([[d.get(i,{i:1}).get(j,0) for j in range(1,9)] for i in range(1,9)],float)
T12=T({1:{2:1},2:{1:1},3:{3:-1,7:-1},4:{8:1},5:{6:1},6:{5:1},8:{4:1}});T34=T({3:{4:1},4:{3:1},5:{5:-1,1:-1},6:{6:-1,2:-1},7:{8:-1,4:-1},8:{3:-1,7:-1}})
T13=T({1:{3:-1,7:-1},2:{2:-1,6:-1},3:{1:-1,5:-1},4:{4:-1,8:-1},5:{7:1},7:{5:1}});T24=T({1:{5:1},2:{4:1},4:{2:1},5:{1:1},6:{8:1},7:{7:-1,3:-1},8:{6:1}})
T14=T({1:{8:1},2:{6:1},3:{7:1},4:{5:1},5:{4:1},6:{2:1},7:{3:1},8:{1:1}});T23=T({1:{1:-1,5:-1},2:{3:1},3:{2:1},6:{7:1},7:{6:1},8:{8:-1,4:-1}})
PM=[(np.eye(8),(0,1,2,3)),(T12@T34,(1,0,3,2)),(T13@T24,(2,3,0,1)),(T14@T23,(3,2,1,0))]
prs=list(itertools.combinations(range(4),2));MON=[]
for n in itertools.product(range(3),repeat=6):
    d=[2-sum(n[k] for k,p in enumerate(prs) if i in p) for i in range(4)]
    if min(d)<0: continue
    for a in itertools.product(*[range(z+1) for z in d]): MON.append((n,a,tuple(z-y for z,y in zip(d,a))))
def squares(h,v):   # tensor -> list of (coef,vector)
    s=2**.5
    if abs(h)==2: return [(1,v[h//2])]
    two=lambda a,b,c:[(c/2,a+b),(-c/2,a-b)]          # c(ab+ba)=c/2[(a+b)^2-(a-b)^2]
    if abs(h)==1: return two(v[h],v[0],1/s)
    return two(v[1],v[-1],6**-.5)+[(2*6**-.5,v[0])]
def structs(s,t,sg):
    sig=np.sqrt(s*t*(4-s-t)+0j);P,_=tens(s,t,sig);r=np.sqrt(s+0j);S_=np.sqrt(s-4+0j);e=r/2;p=S_/2;c=1+2*t/(s-4);sn=2*sig/(r*(s-4));vs=[]
    for n,(a,b) in enumerate([(1,0),(-1,0),(c,sn),(-c,-sn)]):
        I=1j if n<2 else -1j;vs.append({g:I/2**.5*np.array([p,e*b+g*I*a,0,e*a-g*I*b]) for g in(1,-1)}|{0:np.array([0,0,1.,0])+0j})
    q=[P[0],P[1],None,sg*P[3]];n_=np.array([m[0] for m in MON]);a_=np.array([m[1]+m[2] for m in MON]);out=[]
    for h in HE:
        tot=0
        for co in itertools.product(*[squares(h[i],vs[i]) for i in range(4)]):
            w=np.prod([z[0] for z in co]);v=[z[1]@eta for z in co];A=np.array([v[0]@q[1],v[1]@q[0],v[2]@q[0],v[3]@q[0],v[0]@q[3],v[1]@q[3],v[2]@q[3],v[3]@q[1]]);B={pr:v[pr[0]]@eta@v[pr[1]] for pr in prs}
            for M,pi in PM:
                x=M@A;y=np.array([B[tuple(sorted((pi[i],pi[j])))] for i,j in prs]);tot=tot+w*np.prod(x**a_,1)*np.prod(y**n_,1)
        out.append(tot)
    return np.array(out)
def true(s,t):
    """our symmetric contact structures in the notebook's kinematics"""
    P,e=tens(s,t,np.sqrt(s*t*(4-s-t)+0j));P=[P[0],P[1],-P[2],-P[3]];return np.array([contacts([p[None] for p in P],[e[i][h[i]][None] for i in range(4)])[:,0] for h in HE])
def basis_test(s0,t0,sg):
    """rank of the notebook's list of structures, how badly it breaks the exchange (12)(34), and how many <=2-derivative candidates it can't reproduce"""
    M=structs(s0,t0,sg);z=abs(M).max(0);M=M[:,z>1e-12]/z[z>1e-12];sv=np.linalg.svd(M,compute_uv=False);ix={h:i for i,h in enumerate(HE)};st=true(s0,t0)
    sym=max(abs(M[ix[a,b,c,d]]-M[ix[b,a,d,c]]).max() for a,b,c,d in HE);X=np.linalg.lstsq(M,st,rcond=1e-10)[0]
    return dict(rank=int((sv>1e-9*sv[0]).sum()),asymmetry=sym,missed=int((abs(M@X-st).max(0)/abs(st).max(0)>1e-7).sum()),of=st.shape[1])
def eh(P,E):
    o=0
    for i,j,k,l in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        A=vert(P[i],P[j],E[i],E[j]);B=vert(P[k],P[l],E[k],E[l]);q=P[i]+P[j];q2=np.einsum('...a,...a',q,q@eta);d=lambda X:np.einsum('...ab,ab->...',X,eta)
        o=o+(np.einsum('...ab,...ab->...',eta@A@eta,(B+np.swapaxes(B,-1,-2))/2)-d(A)*d(B)/3)/(1+q2)
    return o[None]
def directions():
    """which products of couplings (g11,g12,g13,g22,g23,g33) and massive self-coupling a22 can have their growth cancelled by contact terms of at most two derivatives in the notebook's list?"""
    rows=[]
    for t in(-.7,-3.1,-8.):
        P,e=kin(s,t)
        for h in hel:
            Es=[e[i][h[i]] for i in range(4)];M=np.concatenate([contacts(P,Es),ex(P,Es),eh(P,Es)])
            for N in(3,4,5,6,7): rows.append((M*(s-2)**-N).mean(-1)*R**3)
    A=np.array(rows);nc=A.shape[1]-7;sc=abs(A).max(0)
    for sg,nm in((-1,'corrected sign of p4'),(1,'as coded')):
        G=[A/sc]
        for s0,t0 in((7.3,-1.9),(23.,-5.)):
            st=true(s0,t0);M=structs(s0,t0,sg);z=abs(M).max(0);M=M[:,z>1e-12]/z[z>1e-12];U,S,_=np.linalg.svd(M,full_matrices=False);U=U[:,S>1e-9*S[0]]
            G.append(np.hstack([(st-U@(U.conj().T@st))/sc[:nc]*1e3,np.zeros((len(st),7))]))
        U,S,Vh=np.linalg.svd(np.vstack(G),full_matrices=False);k=S<1e-9*S[0];N=(Vh[k]/sc)[:,nc:];u,sv,w=np.linalg.svd(N/abs(N).max());w=w[:(sv>1e-6).sum()].copy();r=0
        for col in range(7):                                      # row-reduce
            if r==len(w): break
            j=r+abs(w[r:,col]).argmax()
            if abs(w[j,col])<1e-6: continue
            w[[r,j]]=w[[j,r]];w[r]/=w[r,col]
            for q in range(len(w)):
                if q!=r: w[q]-=w[r]*w[q,col]
            r+=1
        print(nm,": allowed directions (g11,g12,g13,g22,g23,g33,a22)\n",np.round(w.real,4)+0.)
if __name__=="__main__":
    for s0,t0 in((7.3,-1.9),(23.,-5.)):
        for sg,nm in((1,'as coded'),(-1,'corrected')): print("s=%g t=%g %s:"%(s0,t0,nm),basis_test(s0,t0,sg),flush=True)
    directions()
