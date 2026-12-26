"""Can a star lighter than the heaviest star be harder to squeeze than the one-segment family says? Yes, on a second branch.
EOS: p=s(eps-1) up to p_t, density jumps to e2, then slope s again. The first branch ends at p_t with mass M1.
We pick e2 so the second branch peaks at mass z*M1, and read Lambda at that peak. Writes two_branch.csv"""
import numpy as np,csv,os
from love import *
def second(s,pt,e2,tol=1e-10):
    """Peak of the second branch: largest stable central pressure above pt."""
    P=[0.,pt];E=[1.,e2];K=[1/s,1/s]
    q=qmax(s)*e2; g=np.geomspace(pt*(1+1e-6),20*q,400); ok=[bool((r:=star(P,E,K,x,1e-8)) and r['ok']) for x in g]
    if not any(ok): return None
    i=max(j for j,o in enumerate(ok) if o)
    if i==len(g)-1: return None
    a,b=g[i],g[i+1]
    for _ in range(45):
        m=.5*(a+b); r=star(P,E,K,m,tol)
        if r and r['ok']: a=m
        else: b=m
    return star(P,E,K,a,tol)
def solve(s,x,z):
    M1=star([0.],[1.],[1/s],x,1e-10)['M']; f=lambda le:(lambda r:None if r is None else (r['M']/M1,r))(second(s,x,np.exp(le)))
    a=np.log(1+x/s+.05); b=a+25; T=lambda t:f(t)
    # mass of the second peak falls as e2 rises
    rb=T(b)
    if rb is None or rb[0]>z: return None
    for _ in range(50):
        m=.5*(a+b); r=T(m)
        if r is None or r[0]>z: a=m
        else: b=m
        if b-a<1e-7: break
    r=T(b); return (r[1],M1,np.exp(b)) if r and abs(r[0]/z-1)<1e-3 else None
def one(s,z):
    Q=qmax(s);Mm=linear(s,Q)['M'];a,b=1e-4*s,Q
    if z>=1: return linear(s,Q)
    for _ in range(50):
        m=.5*(a+b); a,b=(m,b) if linear(s,m)['M']<z*Mm else (a,m)
    return linear(s,a)
if __name__=='__main__':
    out=[]
    for s in (1.,1/3):
        for z in (.5,.7,.9,.999):
            o=one(s,z); print(f"s={s:.3f} z={z} one-segment L={o['L']:.3f} C={o['C']:.4f}")
            for x in (.5,.3,.1,.03,.01,.003,.001):
                r=solve(s,x*s,z)
                if r is None: print('  x',x,'none'); continue
                out.append([s,z,x,r[2],r[1],r[0]['M'],r[0]['C'],r[0]['L'],o['C'],o['L']]); print(f"  p_t/s={x} e2={r[2]:.4g} C={r[0]['C']:.4f} L={r[0]['L']:.4f}",flush=True)
    with open(os.path.join(os.path.dirname(__file__),'../results/two_branch.csv'),'w') as f:
        w=csv.writer(f); w.writerow('s mass_over_heaviest pt_over_s e2_over_e1 M1 M2 C_second Lambda_second C_one_segment Lambda_one_segment'.split()); w.writerows([['%.8g'%v for v in r] for r in out])
