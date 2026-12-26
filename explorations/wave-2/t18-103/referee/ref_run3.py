"""Claim 1: own coding of the 1907.07153 list, own hunt for couplings that pass
every line but go negative.  Claim 3: own rule and own closed form vs brute force."""
from ref_potential import *
from math import sqrt
def paper_list(k):
    l1,l2,l3,l4,r1,r2,r3,r4,a1,a3=[k[c] for c in('l1','l2','l3','l4','r1','r2','r3','r4','a1','a3')]
    B=2*l2+l3; inner=B>abs(l4)
    fs=[l1,l1+l3+2*(l2-abs(l4))]
    if inner: fs.append(l1-l4**2/B)
    quart=abs(4*l2)>abs(l4)
    if quart: fs.append(l1+l3-2*l2-l4**2/(4*l2))
    gs=[r1,r1+r2,(r3+2*r1)/4,(r3-2*abs(r4)+2*(r1+r2))/4]
    if min(fs)<=0 or min(gs)<=0: return -1
    c=[]
    for f,zs in [(l1,0.)]+([(l1-l4**2/B,l4/B)] if inner else []):
        for sg in (1,-1):
            z=a1+a3/2*(1+sg*sqrt(1-zs**2)); c+=[z+2*sqrt(f*r1),z+sqrt(f*(r3+2*r1))]
        c+=[a1+a3/2+2*sqrt(f*(r1+r2)),a1+a3/2+sqrt(f*(r3-2*abs(r4)+2*(r1+r2)))]
    mg=min(gs)
    c.append(a1+a3/2+2*sqrt(fs[1]*mg))
    if quart: c.append(a1+a3/2+2*sqrt(fs[-1]*mg))
    return min(c)
def rule(k,nx=2001,nw=361):
    """my necessary-and-sufficient rule in the wedge: min over (xi,omega) of h+2sqrt(rho1 f)"""
    xi=np.linspace(0,1,nx)[:,None]; w=np.linspace(0,np.pi,nw)[None,:]
    f=k['l1']+(2*k['l2']*np.cos(2*w)+k['l3'])*xi**2+2*k['l4']*xi*np.cos(w)
    if f.min()<=0: return f.min()
    s=np.sqrt(1-xi**2)
    h=k['a1']+2*k['a2']*xi*np.cos(w)+k['a3']/2*(1-np.sign(k['a3'])*s)
    return (h+2*np.sqrt(k['r1']*f)).min()
def closed(k):
    """my closed form for a2=l4=0.  C=l3-2|l2|, s=sqrt(1-xi^2), f=l1+C(1-s^2)"""
    l1,C,r1,a1,a3=k['l1'],k['l3']-2*abs(k['l2']),k['r1'],k['a1'],k['a3']
    if l1<=0 or l1+C<=0: return -1
    G=lambda s:a1+a3/2-abs(a3)/2*s+2*sqrt(r1*max(l1+C*(1-s*s),0))
    m=min(G(0),G(1))
    if C<0:   # G convex in s; stationary where |a3|/2 = 2 sqrt(r1)|C| s/sqrt(f)
        A,c=l1+C,-C; t=abs(a3)/4/sqrt(r1)      # c s = t sqrt(A+c s^2)
        d=c*c-t*t*c
        if d>0:
            s=t*sqrt(A/d)
            if s<1: m=min(m,G(s))
    return m
def draw(r,wedge=True,simple=False):
    k=mk(l1=r.uniform(.05,1),l2=r.uniform(-.6,.6),l3=r.uniform(-1,1.5),l4=r.uniform(-.8,.8),r1=r.uniform(.05,1),r2=r.uniform(0,1),a1=r.uniform(-1.5,.5),a2=r.uniform(-.4,.4),a3=r.uniform(-2.5,2.5))
    k['r3']=2*k['r1']+r.uniform(0,1); k['r4']=r.uniform(-1,1)*(k['r2']+(k['r3']-2*k['r1'])/2)
    if simple: k['a2']=k['l4']=0.
    return k
if __name__=='__main__':
    r=np.random.default_rng(5)
    # Claim 3
    bad=0;amb=0;cnt=[0,0]
    for i in range(1500):
        k=draw(r); a=rule(k,301,121)
        # sphere minimisation as ground truth
        if abs(a)<.01: amb+=1; continue
        if i<250:
            b,_=minimise(k,8,seed=i)
            cnt[int(a>0)]+=1
            if (b>0)!=(a>0): bad+=1; print('mismatch',a,b,k)
    print('claim3 rule vs 20-field minimisation: tested',sum(cnt),cnt,'mismatch',bad)
    bad=0;m=0
    for i in range(4000):
        k=draw(r,simple=True); a=rule(k,801,31); c=closed(k)
        if (a>0)!=(c>0) and min(abs(a),abs(c))>2e-3: bad+=1
        m+=(c>0)
    print('closed form vs rule: 4000, stable',m,'mismatch',bad)
    # Claim 1
    n=ok=viol=0; ex=[]
    for i in range(60000):
        k=draw(r); k['a2']=0.
        p=paper_list(k)
        if p<=0: continue
        ok+=1; a=rule(k,101,31)
        if a<-.002: viol+=1; ex.append((a,k))
    print('claim1: pass list',ok,'of which no floor',viol)
    ex.sort(key=lambda t:t[0]); a,k=ex[0]; print(a,{c:round(v,3) for c,v in k.items()},'sphere min',minimise(k,20)[0]*4,'list slack',paper_list(k))
    nl=[e for e in ex if abs(2*e[1]['l2']+e[1]['l3'])>abs(e[1]['l4']) and e[1]['l2']>0]
    print('  of which with 2l2+l3>|l4|, l2>0:',len(nl))
