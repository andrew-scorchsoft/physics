"""Claim (3): integral of the referee's own T2 over the lower chain.  Charts are rebuilt by literally plumbing SWY B.1
cubics, z_parent=f2(-q/f2^{-1}(z_child)); nothing imported from ../row.  usage: ALPHA n [refs] [bump]
refs YX (row script) or YN (third PCO attached to mu-bar side); bump deforms the compact stub a_i(t) by exp(bump*(t-t0)(1-t0-t)),
a legitimate change of lower section that keeps the necks fixed."""
from t2engine import *
import numpy as np, sys
from numpy.polynomial.legendre import leggauss
al=float(sys.argv[1]) if len(sys.argv)>1 else 3.; n=int(sys.argv[2]) if len(sys.argv)>2 else 14
REF=sys.argv[3] if len(sys.argv)>3 else 'YX'; BUMP=float(sys.argv[4]) if len(sys.argv)>4 else 0.
P_rec={3.:-.688173205561765,5.:-1.72605185772157}[al]          # D469 closed form
K=.137+.291j
M=lambda a,b,c,d:np.array([[a,b],[c,d]],dtype=complex)
ap=lambda g,w:(g[0,0]*w+g[0,1])/(g[1,0]*w+g[1,1]) if abs(w)<1e200 else g[0,0]/g[1,0]
f1,f2,f3=M(2,0,1,2*al),M(1,2*al,-1,2*al),M(1,-2*al,2,0)
def norm3(a,b,c):   # Mobius a->0, b->1, c->infinity, points given as projective pairs
    det=lambda u,v:u[0]*v[1]-u[1]*v[0]
    return np.array([[ a[1]*det(b,c),-a[0]*det(b,c)],[c[1]*det(b,a),-c[0]*det(b,a)]])
pt=lambda g:g@np.array([0,1.])
KK=M(1,0,K,1)
def sewn(q,rot):
    S=M(0,-q,1,0); G=f2@S@np.linalg.inv(f2)               # child frame -> parent frame
    legs=[G@f3,G@f1,f3,f1]; pc=[(G@np.array([a,1.]),np.array([b,1.])) for a in (.5,2,-1) for b in (.5,2,-1)]
    if rot: legs=legs[1:]+legs[:1]
    return legs,pc
def compact(t):
    r0=1/(4*al*al);R=(1+r0)/(al*(1-r0)); t0=4*r0/(1+r0)**2; R=R*np.exp(BUMP*(t-t0)*(1-t0-t)); legs=[M(R*t,0,0,1),M(R*t*(1-t),t,0,1),M(R*(1-t),1,0,1),None]
    pc=[]; 
    for k in range(4):
        z=1-t if k%2 else t; q=[-1.,2.]
        for _ in range(k): q=[1-z/u for u in q]; z=1-z
        pc.append(tuple(np.array([u,1.]) for u in q))
    return legs,pc,r0,4*r0/(1+r0)**2
def frame(legs,pc,word):
    d,y=(0,1) if word==1 else (1,0); p=[pt(g) if g is not None else np.array([1.,0]) for g in legs]
    N=KK@norm3(p[d],p[2],p[3]); Dg=N@legs[d]; dt=np.linalg.det(Dg)
    ev_=lambda u:(lambda v:v[0]/v[1])(N@u)
    return ev_(p[y]),np.log(dt/Dg[1,1]**2+0j),[(ev_(a),ev_(b)) for a,b in pc]
def num(z): return A(repr(float(z.real)),repr(float(z.imag)))
def dens(fam,s,word,h):
    y,l,pc=frame(*fam(s),word); a=[frame(*fam(s+e*h),word) for e in (1,-1,2,-2)]
    D=lambda i:(8*(a[0][i]-a[1][i])-(a[2][i]-a[3][i]))/(12*h)
    X,NN=1/(1+K),1/K; P=dict(D=A(0),Y=num(y),X=num(X),N=num(NN)); v=dict(Y=num(D(0)),L=num(D(1)))
    return sum(complex(T2(P,v,[num(p),num(q)],REF)) for p,q in pc)/len(pc)
def integ(word):
    g,w=leggauss(n); r0=1/(4*al*al);t0=4*r0/(1+r0)**2; out=0
    L=lambda q:sewn(q,0); Rr=lambda q:sewn(q,1); Cc=lambda t:compact(t)[:2]
    c=(dens(L,1e-4,word,1e-5)*1e-4).real; c=round(c*64)/64
    for x,ww in zip((g+1)/2,w/2):
        out+=ww*(dens(L,x,word,1e-3*x)-c/x)-ww*dens(Rr,x,word,1e-3*x)
        t=t0+(1-2*t0)*x; out+=ww*(1-2*t0)*dens(Cc,t,word,1e-3*t)
    return out,c
if __name__=='__main__':
    (a,c1),(b,c2)=integ(1),integ(2); l=np.log(al)
    print(f'alpha={al} n={n}: word1 {a:.8f} word2 {b:.8f} poles {c1} {c2}'); s=np.sign((a-b).real/(-8*P_rec))
    print('  difference/(-8P)=',(a-b)/(-8*P_rec),'  word1/(-4P-log/4)=',a/(-4*P_rec-l/4),' word2/(4P-log/4)=',b/(4*P_rec-l/4))
    if BUMP: assert abs(abs((a-b)/(8*P_rec))-1)>1e-3; print('  the number moves with the lower section: it is not an invariant'); sys.exit()
    assert c1==c2 and abs(abs((a-b)/(8*P_rec))-1)<2e-4
    sl=1 if REF=='YX' else -1       # with the other reference each word moves by log(alpha)/2 and the pole flips; the difference does not
    assert abs(a*s/(-4*P_rec-sl*l/4)-1)<2e-4 and abs(b*s/(4*P_rec-sl*l/4)-1)<3e-4; print('PASS')
