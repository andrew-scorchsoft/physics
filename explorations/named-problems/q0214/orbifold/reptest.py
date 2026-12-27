"""Independent test of the last anomaly bit: in the -1 sector, at every momentum p in I (fixed by all of Q8), the twist-field
space D_p (ground states, right-moving NS, left-moving NS doublet) must be an honest Q8 representation.
Prints the traces (1;-1;i;j;k) divided by the left doublet, and the irrep multiplicities, against the cocycle anomaly."""
from test_frames import *
from collections import Counter
def D_traces(s,i,j,box=2):
    S=s.secs(i,j); I=s.Ibasis()
    G=lambda u,v:sum((F(u[a])*s.Q[a,b]*v[b] for a in range(s.N) for b in range(s.N) if s.Q[a,b]),F(0))
    out=Counter()
    pts=[]
    den=4
    for t in itertools.product(range(-box*den,box*den+1),repeat=len(I)):
        pts.append([sum((F(x,den)*F(int(sp.Rational(v[a]).p),int(sp.Rational(v[a]).q)) for x,v in zip(t,I)),F(0)) for a in range(s.N)])
    def coef(nm,a,b):
        sec=S[nm]; c,l,r=sec.transform(a,b)
        L0=gso_series(l,0,0).get(F(0),0); rn=gso_series(r,0,F(-1,2)).get(F(-1,2),0) if a and nm=='-1' or a==2 else 0
        X=[s.amb(sec.X,[int(q==k) for q in range(sec.r)]) for k in range(sec.r)]
        QX=[[sum(int(s.Q[a_,b_])*x[b_] for b_ in range(s.N) if s.Q[a_,b_]) for a_ in range(s.N)] for x in X]
        res=[]
        for p in pts:
            m=[sum((pa*q for pa,q in zip(p,qx) if pa and q),F(0)) for qx in QX]
            res.append(c[sec.index([int(x) for x in m])]*L0*np.conj(rn)/2 if all(isint(x) for x in m) else 0)
        return res
    T=[coef('-1',1,0),coef('-1',1,1)]+[coef(x,2,1) for x in 'ijk']
    for t in zip(*T):
        if abs(t[0])>1e-6: out[tuple(int(round(z.real)) if abs(z-round(z.real))<1e-6 else complex(round(z.real,3),round(z.imag,3)) for z in t)]+=1
    return out
def honest(t):
    d,m,a,b,c=t
    mult=[d+m+2*(a+b+c),d+m+2*(a-b-c),d+m+2*(b-a-c),d+m+2*(c-a-b)]
    return all(x%8==0 and x>=0 for x in mult) and (d-m)%4==0
if __name__=='__main__':
    nm=sys.argv[1]; s=Setup(*FR[nm]); L=list(s.lifts()); G0=Group([L[0][1],L[0][2]]); Z=cycles(G0.tab)
    seen=Counter()
    for k,i,j in L:
        S=s.secs(i,j)
        if not all(s.levelmatch(S[x]) for x in ('-1','i','j','k')): continue
        al=alpha(s.L,G0,Group([i,j])); d=max((sum(c*al(*x) for x,c in z.items())%1).denominator for z in Z)
        t=D_traces(s,i,j); seen[(d,tuple(sorted((x,honest(x)) for x in t)))]+=1
    for (d,t),n in seen.items():
        print(n,'lifts; relative anomaly order',d,'; honest rep:',all(h for x,h in t)); [print('     traces (1,-1,i,j,k)',x,'honest' if h else 'NOT a rep') for x,h in t]
