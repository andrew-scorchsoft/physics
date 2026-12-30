"""A counterexample to "strictly faster than s^2 in any such theory" (arXiv:2311.00022), on that paper's own terms:
one massive spin-2 particle, minimally coupled to a massless graviton (2g1=g2=2g3), every other cubic coupling zero,
plus contact terms with at most two derivatives and real coefficients. Then no helicity amplitude grows faster than s^2 at fixed t.
Units m=1, metric mostly plus, all momenta incoming. leftover() returns the numbers quoted in the paper."""
import numpy as np,itertools
from functools import reduce
eta=np.diag([-1.,1,1,1])
def kin(s,t):
    s=np.asarray(s,complex);r=np.sqrt(s);rm=np.sqrt(s-4);E=r/2;p=rm/2;c=1+2*t/(s-4);sn=np.sqrt(-t+0j)*2/rm*np.sqrt(1+t/(s-4));z=0*E;o=z+1
    def leg(cs,ss,conj):
        e={0:np.stack([p,E*ss,z,E*cs],-1)}
        for l in(1,-1): e[l]=np.stack([z,-l*cs*o,(1j if conj else -1j)*o,l*ss*o],-1)/2**.5
        O=lambda a,b:np.einsum('...a,...b->...ab',e[a],e[b])
        return {2:O(1,1),-2:O(-1,-1),1:(O(1,0)+O(0,1))/2**.5,-1:(O(-1,0)+O(0,-1))/2**.5,0:(O(1,-1)+O(-1,1)+2*O(0,0))/6**.5}
    P=[np.stack(v,-1) for v in([E,z,z,p],[E,z,z,-p],[-E,-p*sn,z,-p*c],[-E,p*sn,z,p*c])]
    return P,[leg(1.,0*o,0),leg(-1.,0*o,0),leg(c,sn,1),leg(-c,-sn,1)]
low=lambda v:v@eta
def vert(p1,p2,E1,E2):
    """T^{mu nu} from the squared vertex; index up; exactly conserved"""
    q=p1+p2;I=np.eye(4);d=(p1-p2)/2
    # F^mu=d^mu e1.e2 + (e1.p2) e2^mu + (e2.p3) e1^mu, p3=-q ; e's carry upper index
    M=np.einsum('...m,ab->...mab',d,eta)+np.einsum('...a,mb->...mab',low(p2),I)-np.einsum('...b,ma->...mab',low(p1),I)
    return np.einsum('...mab,...ncd,...ac,...bd->...mn',M,M,E1,E2)
def exchange(P,E):
    o=0
    for i,j,k,l in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        A=vert(P[i],P[j],E[i],E[j]);B=vert(P[k],P[l],E[k],E[l]);q=P[i]+P[j];q2=np.einsum('...a,...a',q,low(q))
        Al=np.einsum('ma,...mn,nb->...ab',eta,A,eta);o=o+(np.einsum('...ab,...ab->...',Al,B)-.5*np.einsum('...ab,ab->...',A,eta)*np.einsum('...ab,ab->...',B,eta))/q2
    return o
def contacts(P,E):
    X=[e@eta for e in E];pl=[low(p) for p in P];tr=lambda *a:np.einsum('...aa->...',reduce(np.matmul,a))
    dot=lambda i,j:np.einsum('...a,...a',P[i],pl[j]);out={}
    ch=lambda a,js,b:np.einsum('...a,...ab,...b->...',pl[a],reduce(np.matmul,[X[j] for j in js]),P[b])
    def acc(k,v): out[k]=out.get(k,0)+v
    for w in itertools.permutations(range(4)):
        i,j,k,l=w
        acc('dt',tr(X[i],X[j])*tr(X[k],X[l]));acc('st',tr(X[i],X[j],X[k],X[l]))
        acc('dt s12',tr(X[i],X[j])*tr(X[k],X[l])*dot(i,j));acc('st s12',tr(X[i],X[j],X[k],X[l])*dot(i,j));acc('st s13',tr(X[i],X[j],X[k],X[l])*dot(i,k))
        for a in range(4):
            for b in range(4):
                if w[a]!=i and w[b]!=i: acc(('1',a,b),ch(w[a],[i],w[b])*tr(X[j],X[k],X[l]))
                if w[a]!=i and w[b]!=j: acc(('2',a,b),ch(w[a],[i,j],w[b])*tr(X[k],X[l]))
                if w[a]!=i and w[b]!=l: acc(('4',a,b),ch(w[a],[i,j,k,l],w[b]))
    return np.array([out[k] for k in sorted(out,key=str)])
def leftover(ts=(-.7,-2.3,-9.),R=150.,n=18,Nmax=7):
    """solve for the contact terms by least squares over all 625 helicity amplitudes. Growth coefficients: s^3 up to s^Nmax."""
    hel=list(itertools.product(range(-2,3),repeat=4));s=R*np.exp(2j*np.pi*(np.arange(n)+.5)/n);A=[];b=[]
    for t in ts:
        P,e=kin(s,t)
        for h in hel:
            Es=[e[i][h[i]] for i in range(4)];C=contacts(P,Es);X=exchange(P,Es)
            for N in range(3,Nmax+1): A.append((C*s**-N).mean(-1));b.append((X*s**-N).mean(-1))
    A=np.array(A);b=np.array(b);sc=abs(A).max(0);c,_,rk,_=np.linalg.lstsq(A/sc,-b,rcond=1e-10)
    return dict(structures=A.shape[1],rank=int(rk),before=abs(b).max(),after=abs(A/sc@c+b).max(),imaginary=abs(c.imag).max())
if __name__=="__main__": print(leftover())
