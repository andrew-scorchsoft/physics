"""Direct calculation on a dyon (charge ratio 3:4) with parity-even terms, compared with the rotated electric-frame prediction."""
from tides import *
import itertools
class Dy(Fields):
    """Dyon: A_t scaled by co, A_phi=-si*c plus dual potentials."""
    def __init__(s,p,L,c0,co,si,sb,K=3):
        super().__init__(p,L,c0,K); s.co,s.si=co,si; s.A[0]=s.A[0]*co%p; s.Av[3]=0
        s.put(s.A,3,0,[sb*si%p]+[0]*(L-1),jet([Fraction(0),Fraction(1)],c0,K,p)); s.pp=[1]
def dual_even(p,L,a,e):  # b'=(x^2/y^2) a ; a_t=y^{e+1}a -> b=y^e b_n
    q=cv(a,ser(L,2,p),L,p); return [q[n]*pow((e+n)%p,-1,p)%p if (e+n)%p else (0 if q[n]==0 else 1/0) for n in range(L)]
def dual_odd(p,L,h,b,e,s1,l): # a_t = y^{e+1}[...]: (l(l+1)) from curl; a P : -a P' c-comp = y^2 b' + s1*h
    r=[((e+n)*b[n]*s1+0)%p for n in range(L)]; return r
def test(l,phi=(Fraction(3,5),Fraction(4,5))):
    p=PRIMES[0];L=7;M=lambda f:f.numerator*pow(f.denominator,-1,p)%p; co,si=M(phi[0]),M(phi[1]); c=Calc(p,L)
    def put(F,m,par,md,e,sb):
        if par=='e':
            g={k:md[k] for k in ('H0','H2','K')}; F.mode(m,l,{**g,'a':[co*v%p for v in md['a']],'b':[S1*si*v%p for v in dual_even(p,L,md['a'],e)]})
        else:
            # dual a_t: a = S2*(x^2*(y^2/x^2)*... ) computed from *F_{t c}: a_n y^{e+1}: y^2/x^2 b' + h/x^2
            bp=[(e+n)*md['b'][n]%p for n in range(L)]; t=[(bp[n]*S2+md['h'][n]*S3)%p for n in range(L)]; at=cv(t,ser(L,-2,p),L,p)
            F.mode(m,l,{'h':md['h'],'b':[co*v%p for v in md['b']],'a':[si*v%p for v in at]})
    # fix signs from the field equations of the rotated mode itself
    good={}
    for par in 'eo':
        md=c.m(l,par,'Ur'); e=EXP['Ur'](l)
        for S1,S2,S3 in itertools.product((1,p-1),repeat=3):
            F=Dy(p,L,3,co,si,1); globals().update(S1=S1,S2=S2,S3=S3); put(F,1,par,md,e,1); o,ov=F.run(e,0,0)
            if not o[1:15,1,:4].any() and not o[1:15,0].any(): good.setdefault(par,(S1,S2,S3))
    print('signs',{k:tuple(1 if x==1 else -1 for x in v) for k,v in good.items()}); S1=good['e'][0]; S2,S3=good['o'][1:]; globals().update(S1=S1,S2=S2,S3=S3)
    # corrected dyonic background for real operators
    N=L-1; un=[(nm,n) for n in range(N) for nm in ('H0','H2','a') if (nm,n)!=('H0',0)]; tests=[(nm,n) for n in range(N) for nm in ('H0','H2','K','a')]
    U=lambda n:[int(i==n) for i in range(L)]; rows=[];src=[]; ops=('F2sq','F4')
    for nm,n in tests:
        F=Dy(p,L,2,co,si,1);F.mode(2,0,{nm:U(0)});o,ov=F.run(0,-1-n,1,c.im);src.append({k:c.at(o,ov,OPS[k],2,n) for k in ops}); r=[]
        for um,k in un: F=Dy(p,L,2,co,si,1);F.mode(2,0,{nm:U(0)});F.mode(1,0,{um:U(k)});o,ov=F.run(0,-1-n,0);r.append(c.at(o,ov,0,3,n))
        rows.append(r)
    out={}
    for k in ops:
        R,piv=rref([r+[-q[k]%p] for r,q in zip(rows,src)],p,range(len(un))); assert all(z[-1]==0 for z in R[len(piv):])
        g={nm:[0]*L for nm in ('H0','H2','a')}
        for i,(nm,n) in enumerate(un): g[nm][n]=R[piv[i]][-1] if i in piv else 0
        for (pa,A),(pb,B) in ((('e','Ur'),('e','Vs')),(('e','Ur'),('e','Us')),(('e','Ur'),('o','Us')),(('e','Ur'),('o','Vs')),(('o','Ur'),('o','Us')),(('o','Ur'),('e','Us'))):
            es,et=EXP[A](l),EXP[B](l);t=0
            for c0,w in zip(*c.nodes(l,l)):
                F=Dy(p,L,c0,co,si,1);put(F,1,pa,c.m(l,pa,A),es,1);put(F,2,pb,c.m(l,pb,B),et,1);o,ov=F.run(es,et,1,c.im);r=c.at(o,ov,OPS[k],3,-1-es-et)
                F.mode(4,0,g);o,ov=F.run(es,et,0);t+=w*(r+c.at(o,ov,0,7,-1-es-et))
            out[k,pa+A,pb+B]=t%p
    # prediction from the electric frame: F2sq = S^2+Sb^2+2 S Sb,  F4 = (S^2+Sb^2)/4 + (3/2) S Sb ; S^2 rotates by exp(4 i phi)
    a,b=phi; c2,s2=a*a-b*b,2*a*b; c4,s4=c2*c2-s2*s2,2*c2*s2; ok=True; signs=set()
    for (k,x,y),v in out.items():
        if k not in ('F2sq','F4'): continue
        r=c.res(l,(x[0],x[1:]),(y[0],y[1:]),0,['FF_FF','FF_FbFb']); u,w=(Fraction(1),Fraction(2)) if k=='F2sq' else (Fraction(1,4),Fraction(3,2))
        if x[0]==y[0]: ok&=(v-(M(2*u*c4)*r['FF_FF']+M(w)*r['FF_FbFb']))%p==0
        else: q=M(2*u*s4)*r['FF_FF']*pow(c.im,-1,p)%p; signs.add(1 if (v-q)%p==0 else -1 if (v+q)%p==0 else 0)
    print('dyon l=%d: same-parity residues match: %s; mixed-parity residues match up to one overall sign: %s; all nonzero mixed: %s'%(l,ok,len(signs)==1 and 0 not in signs,all(v for (k,x,y),v in out.items() if k=='F2sq' and x[0]!=y[0])))
    return ok and len(signs)==1 and 0 not in signs
if __name__=='__main__': test(2)
