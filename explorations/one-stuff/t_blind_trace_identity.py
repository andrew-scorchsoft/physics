"""T-BLIND check: trace identities behind the no-go, in exact Pauli-string algebra on the infinite lattice.
A density is a dict {Pauli string: coefficient}; a string is a sorted tuple of (site tuple, 'X'|'Y'|'Z').
Checks, for random traceless Hermitian h (1D and 2D):
 (1) P := -i[K,H], K = sum x_1 h_x (always local and translation invariant)
     S := tr(h_0 [K,P]) = -2i |P|^2,  whereas Poincare needs S = +i |H|^2
 (2) dilatation: tr(p_0 [D,P]) = 0 for D = sum x_1 p_x,  whereas i[D,P] = -P needs i |P|^2
 (3) XXZ chain, where [H,P] = 0 (Thacker ladder): size of the defect E = [K,P] - iH against |H|
"""
import itertools, random
MUL={('X','Y'):('Z',1j),('Y','Z'):('X',1j),('Z','X'):('Y',1j),('Y','X'):('Z',-1j),('Z','Y'):('X',-1j),('X','Z'):('Y',-1j)}
def comm(a,b):
    out={}
    for s,c in a.items():
        ds=dict(s)
        for t,e in b.items():
            r=dict(ds); ph=1; anti=0
            for site,p in t:
                if site in r:
                    q=r[site]
                    if q==p: del r[site]
                    else:
                        r[site],f=MUL[(q,p)]; ph*=f; anti^=1
                else: r[site]=p
            if anti:
                k=tuple(sorted(r.items())); out[k]=out.get(k,0)+2*c*e*ph
    return {k:v for k,v in out.items() if abs(v)>1e-13}
def shift(a,v): return {tuple((tuple(i+j for i,j in zip(s,v)),p) for s,p in k):c for k,c in a.items()}
def add(a,b,f=1):
    o=dict(a)
    for k,v in b.items(): o[k]=o.get(k,0)+f*v
    return {k:v for k,v in o.items() if abs(v)>1e-12}
def canon(a):
    """Representative of the translation-invariant sum: move the smallest site of every string to the origin."""
    o={}
    for k,c in a.items():
        m=min(s for s,_ in k); kk=tuple((tuple(i-j for i,j in zip(s,m)),p) for s,p in k); o[kk]=o.get(kk,0)+c
    return {k:v for k,v in o.items() if abs(v)>1e-12}
def form(a,b):
    a,b=canon(a),canon(b); return sum(v*b.get(k,0) for k,v in a.items())
def tr(a,b): return sum(v*b.get(k,0) for k,v in a.items())
def box(R,d): return itertools.product(range(-R,R+1),repeat=d)
def total(a,b,R,d,w=lambda x:1):
    """density at 0 of [sum w(x) a_x, B] through pieces [a_x, b_0] with relative weight; see use below"""
    o={}
    for x in box(R,d):
        if w(x): o=add(o,comm(shift(a,x),b),w(x))
    return o
def first_moment_pair(z,a,b,R,d):
    """tr( z_0 [sum_x x_1 a_x, sum_y b_y] ), exact finite sum"""
    s=0
    for x in box(R,d):
        if x[0]==0: continue
        c=comm(z,shift(a,x))               # tr(z[a,b]) = tr([z,a]b)
        if c: s+=x[0]*sum(tr(c,shift(b,y)) for y in box(R+3,d))
    return s
def run(h,d,R,name):
    # [K,H] = sum_{x,z} x [h_x,h_z] = 1/2 sum (x-z)[h_x,h_z]: density at z=0 is 1/2 sum_x x_1 [h_x,h_0]
    p={k:-1j*v/2 for k,v in total(h,h,R,d,lambda x:x[0]).items()}; p=canon(p)
    S=first_moment_pair(h,h,p,2*R,d); F=first_moment_pair(p,p,p,2*R,d)
    print(f"{name}: |H|^2={form(h,h).real:.5f} |P|^2={form(p,p).real:.5f}  tr(h0[K,P])/i={(S/1j).real:.5f}  -2|P|^2={-2*form(p,p).real:.5f}  dilatation pairing={abs(F):.1e}")
    return p
if __name__=="__main__":
    random.seed(1)
    for t in range(3):
        h={}
        for a,b in itertools.product(' XYZ',repeat=2):
            k=tuple(((i,),q) for i,q in enumerate((a,b)) if q!=' ')
            if k: h[k]=random.gauss(0,1)
        run(h,1,2,f"1D random {t}")
    for t in range(2):
        h={}
        for e in ((1,0),(0,1)):
            for a,b in itertools.product('XYZ',repeat=2):
                if random.random()<.35: h[(((0,0),a),(e,b)) if (0,0)<e else ((e,b),((0,0),a))]=random.gauss(0,1)
        h[(((0,0),'Z'),)]=random.gauss(0,1)
        run(h,2,1,f"2D random {t}")
    for D in (0.,.5,1.,2.):
        h={(((0,),q),((1,),q)):(D if q=='Z' else 1.) for q in 'XYZ' if not(q=='Z' and D==0)}
        p=run(h,1,2,f"XXZ Delta={D}")
        hp=canon(total(h,p,5,1)); 
        # [K,P] is translation invariant as [H,P]=0. Density: sum_y [x h_x,p_y], collected at canonical position 0
        kp={}
        for x in range(-8,9):
            for y in range(-14,15):
                for k,v in comm(shift(h,(x,)),shift(p,(y,))).items():
                    if min(s for s,_ in k)==(0,): kp[k]=kp.get(k,0)+x*v
        E=add(kp,canon(h),-1j); n=lambda a:sum(abs(v)**2 for v in a.values())**.5
        P2=form(p,p).real; H2=form(h,h).real
        print(f"   [H,P]=0: {len(hp)==0};  defect |[K,P]-iH|/|H| = {n(E)/n(h):.4f}; proved floor 1+2|P|^2/|H|^2 = {1+2*P2/H2:.4f}")
