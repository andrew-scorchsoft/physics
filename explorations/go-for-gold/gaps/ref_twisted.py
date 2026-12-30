"""Independent check of the k=N claim for prime N and N=15. (1) S-transform the untwisted trace Theta_I(-taubar)/eta_g(tau) numerically, using the real
fixed lattice I, and compare with a Fock-space count of the g-twisted sector.  (2) From that count, list which Q^2/2 mod 1 are light, and get k.
usage: ref_twisted.py reps.npz"""
from ref_leech import *
from cypari import pari
import cmath
pari.allocatemem(10**9);R=np.load(sys.argv[1]);G=R['G'];pi=cmath.pi
def eta(t):
    p=cmath.exp(2j*pi*t/24);
    for k in range(1,400): p*=1-cmath.exp(2j*pi*t*k)
    return p
def fock(m,N,mx):       # twisted left oscillators: a-cycle -> modes k/a ; integer coefficients of q^{l/N}
    c=[0]*(mx+1);c[0]=1
    for a,mult in m.items():
        for k in range(1,mx+1):
            e=k*N//a
            if e>mx: break
            for _ in range(mult):
                for i in range(e,mx+1): c[i]+=c[i-e]
    return c
for f in ('1^4.5^4','1^3.7^3','1^2.11^2','1^1.3^1.5^1.15^1'):
    m={int(t.split('^')[0]):int(t.split('^')[1]) for t in f.split('.')};N=max(m);A=R[f];I=ker(A-np.eye(24,dtype=int));GI=I@G@I.T;r=len(I);d=int(fm(GI).det())
    Gp=pari.matrix(r,r,[int(v) for q in GI for v in q]);Gi=Gp**-1
    def theta(M,y,cut):  # sum exp(-pi y x.M.x)
        den=int(M.denominator());b=int(cut*den);tot=1
        L=pari.qfminim(M*den,b,10**7,2)[2];Mf=np.array([[float(M[i,j]) for j in range(r)] for i in range(r)])
        X=np.array([[int(v) for v in L[j]] for j in range(len(L))],float).reshape(-1,r)
        return 1+2*np.exp(-pi*y*np.einsum('ij,jk,ik->i',X,Mf,X)).sum()
    y=1.0;E=F(-1,24)*sum(F(c,a) for a,c in m.items())
    lhs=theta(Gp,1/y,12)/np.prod([eta(a*1j/y)**c for a,c in m.items()])*(1/y)**0       # untwisted trace at tau=i/y
    ct=fock(m,N,900);rhs=theta(Gi,y,12)*sum(c*np.exp(-2*pi*y*(float(E)+l/N)) for l,c in enumerate(ct))
    w=y**(r/2-sum(m.values())/2)
    print(f,'det I',d,' |difference| untwisted-S vs twisted count:',abs(lhs*w-rhs)/abs(rhs),' lowest level',E,' counts at Delta=E+l/N:',ct[:6],'...',)
    light={int(-(E+F(l,N))*N)%N for l in range(N+1) if ct[l] and E+F(l,N)<=0}            # Q^2/2 mod 1 in units 1/N
    print('   g-sector light Q^2/2 in units 1/N:',sorted(light),' failing fraction of classes',F(N-len(light),N))
    pw=lambda k:{a//gcd(a,k):0 for a in m}
    def shp(k):
        o={}
        for a,c in m.items(): h=gcd(a,k);o[a//h]=o.get(a//h,0)+c*h
        return o
    bad={}
    for k in range(1,N):
        s=shp(k);M=N//gcd(N,k);Ek=F(-1,24)*sum(F(c,a) for a,c in s.items())
        for n in range(N):                                  # Q: winding 1/N.. sector 1, momentum n, gamma=0: Q^2/2=n/N
            D=(-F(k*k*n,N))%1;D=D-1 if D>0 and D-1>=Ek else D   # lightest level allowed by level matching and vacuum energy (any phase)
            if D>0: bad[k]=(n,str(D));break
    print('   every k<N fails:',set(bad)==set(range(1,N)),' witnesses (momentum, lightest Delta):',dict(list(bad.items())[:5]))
    n,D=bad[1];Dm=max(((-F(n,N))%1,n) for n in range(2,N) if -F(n,N)<E)
    print('   mildness for Q^2/2=n/N: m^2/Q_L^2 at Q_R=0, max over n:',max(1+((-F(n,N))%1)/F(n,N) for n in range(2,N)))
