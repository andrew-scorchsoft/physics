"""Referee 2: critical caps. Second branch at m: on the curve (p_c, jump) with M=m, maximise a stability number. The family is stable
somewhere on that curve iff the number is > 0. Fast: -> sign of the zero-mode surface value F with the fast junction; slow: same, slow junction.
Family: nuclear to nt, slope s to the M0 star, one jump, slope s."""
import sys;from referee2_eos import *
from scipy.optimize import brentq,minimize_scalar
def reach(E,M0,hmax=2.5):
    """h of the first star with mass M0 on the first branch, or None"""
    a=.05;pm=0;h=a
    while h<hmax:
        s=E.star(h)
        if s is None: h+=.01;continue
        if s['M']>=M0: return brentq(lambda x:E.star(x)['M']-M0,h-.02,h,xtol=1e-13)
        if s['M']<pm-1e-9 and s['M']>.5: 
            r=minimize_scalar(lambda x:-E.star(x)['M'],bounds=(h-.04,h),method='bounded',options=dict(xatol=1e-7))
            return brentq(lambda x:E.star(x)['M']-M0,h-.04,r.x) if -r.fun>=M0 else None
        pm=s['M'];h+=.02
    return None
def first(model,nt,s,M0=2.):
    E=EOS(model,nt); T=E.copy().css(s); h=reach(T,M0)
    if h is None or h<E.h: return None
    return E.css(s,h1=h)
def tail(E,s,de): return E.copy().jump(de).css(s)
def ind(E,s,de,dh,fast,N=60):
    T=tail(E,s,de); S=T.star(E.h+dh,fast,N)
    if S is None: return None
    # number of zero modes crossed: want nodes==0 and F>0 ; continuous measure: F/z
    S['g']=S['F'] if S['nodes']==0 else -abs(S['F'])-1e-9
    return S
def dejump(E,s,dh,m,hi=200.):
    f=lambda l:tail(E,s,exp(l)).star(E.h+dh)['M']-m
    a,b=log(1e-3),log(hi)
    if f(a)<0 or f(b)>0: return None
    return exp(brentq(f,a,b,xtol=1e-12))
def curve(E,s,fast,m=1.4,N=60,grid=None):
    grid=np.geomspace(2e-3,1.5,26) if grid is None else grid; out=[]
    for d in grid:
        de=dejump(E,s,d,m)
        if de is None: continue
        S=ind(E,s,de,d,fast,N); S['de']=de;S['dh']=d; out.append(S)
    return out
def norm(S): # dlnM/dlnpc-like number: F relative to z; sign is what matters
    return S['F']/abs(S['z']) if S['nodes']==0 else -1.
def best(E,s,fast,m=1.4):
    C=curve(E,s,fast,m)
    if not C: return None
    j=max(range(len(C)),key=lambda i:norm(C[i])); return C[j],C
def peak(E,s,fast,m=1.4,N=60):
    """largest of F (scaled) over the M=m curve, golden section round the best grid point; also Lambda there"""
    C=[x for x in curve(E,s,fast,m,N,np.geomspace(.02,1.3,24))]
    if not C: return None
    sc=lambda x:x['F']*exp(0)/(1+abs(x['z'])) if x['nodes']==0 else -abs(x['F'])/(1+abs(x['z']))
    # F itself changes sign smoothly (z passes through infinity at the surface first), so use F over a smooth positive scale
    def val(d):
        de=dejump(E,s,d,m); S=ind(E,s,de,d,fast,N); S['de'],S['dh']=de,d; return (S['F'] if S['nodes']<=1 else -1e30)*S['dh']**1.5,S
    V=[val(x['dh']) for x in C]; j=max(range(len(V)),key=lambda i:V[i][0])
    a=C[max(j-1,0)]['dh'];b=C[min(j+1,len(C)-1)]['dh']
    r=minimize_scalar(lambda d:-val(d)[0],bounds=(a,b),method='bounded',options=dict(xatol=1e-6))
    return max(val(r.x),V[j],key=lambda t:t[0])
def crit(model,nt,fast,m=1.4,M0=2.,N=60,lo=None,hi=1.):
    """least s with a stable m star beyond the jump; first bisects for the least s reaching M0"""
    a,b=.05,1.
    for _ in range(22):
        c=.5*(a+b); a,b=(a,c) if first(model,nt,c,M0) is not None else (c,b)
    s2=b
    g=lambda s:peak(first(model,nt,s,M0),s,fast,m,N)
    p=g(s2*1.0002)
    if p and p[0]>0: return s2,s2,p[1]
    a,b=s2*1.0002,hi
    q=g(b)
    if not(q and q[0]>0): return s2,None,None
    for _ in range(20):
        c=.5*(a+b); q=g(c); a,b=(a,c) if q and q[0]>0 else (c,b)
    return s2,b,g(b)[1]
if __name__=='__main__':
    for fast in ((1,0) if len(sys.argv)<2 else (int(sys.argv[1]),)):
        for nt in (.75,.85,1,1.25,1.5,2):
            for m in READ:
                s2,sc,S=crit(m,nt,fast)
                print('fast' if fast else 'slow',nt,m,'s(2 suns) %.4f'%s2,'crit',sc and '%.4f'%sc, S and 'R %.2f Lam %.1f de %.3f'%(S['R'],S['Lam'],S['de']),flush=True)
