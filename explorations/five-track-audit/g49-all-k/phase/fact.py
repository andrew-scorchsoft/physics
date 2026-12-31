"""Worldsheet factorisation test.  All four vertices in -1/2 picture, one boundary order.
For single-weight components the correlator is K x^{e12}(1-x)^{e23}; both exponents -1 => K(1/s+1/t).
Field theory (e^{-S}): coefficient of Tr(F1F2F3F4): s: T12.T34 G ; t: -T23.T41 G (minus = cyclic Grassmann move)."""
import numpy as np, itertools as it
eta=np.zeros((3,4,4));etab=np.zeros((3,4,4))
for a in range(3):
    for m in range(3):
        for n in range(3):
            eta[a,m,n]=etab[a,m,n]=np.linalg.det(np.eye(3)[[a,m,n]])
    eta[a,3,a]=1;eta[a,a,3]=-1;etab[a,3,a]=-1;etab[a,a,3]=1
S=np.array([eta[a] for a in range(3)]+[1j*etab[a] for a in range(3)])
Sb=np.array([-eta[a] for a in range(3)]+[1j*etab[a] for a in range(3)])
for a in range(6):
    for b in range(6): assert np.allclose(S[a]@Sb[b]+S[b]@Sb[a],2*(a==b)*np.eye(4))
tau=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
sig=np.array([np.eye(2)]+[1j*t for t in tau]); sigb=np.array([np.eye(2)]+[-1j*t for t in tau])
ehat=np.array([[0,1.],[-1,0]])
eps_dn_ud=-ehat   # eps^{1dot2dot}=-1 (and same numerically for lower)
C=1.7
# --- weights: operator S^{adot}Theta^A for lambda, S_alpha... for theta, Theta_A for mu, mubar
wt4=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/2.
def q(f):
    k,i=f[0],f[1:]
    if k=='l': s=[-.5,.5][i[0]]; return np.r_[s*np.ones(2)*np.array([1,1]),-wt4[i[1]]]
    if k=='t': s=[-.5,.5][i[0]]; return np.r_[s,-s,wt4[i[1]]]
    return np.r_[0,0,wt4[i[0]]]
def expo(f,g):
    e=-.25+q(f)@q(g)
    if 'm' in (f[0]+g[0]) or 'M' in (f[0]+g[0]):
        if f[0] in 'mM' and g[0] in 'mM': e-=.5      # Delta Deltabar ~ z^{-1/2}
    return e
def T(c,rd,f,g):
    """coefficient of Tr(f g B) -> vectors over bosons chi(6),a(4),w(2),wb(2)[as upper=w_dagger]"""
    out=np.zeros(14,complex); L,R,El,Ft,K,tr=rd['L'],rd['R'],rd['E'],rd['F'],rd['K'],rd['col']
    a,b=f[0],g[0]
    if a+b=='ll': out[:6]=tr*-2*c['ll']*El[f[1],g[1]]*Sb[:,f[2],g[2]]
    elif a+b=='tt': out[:6]=tr*-2*c['tt']*Ft[f[1],g[1]]*S[:,f[2],g[2]]
    elif a+b in('tl','lt'):
        t,l=(f,g) if a=='t' else (g,f)
        if t[2]==l[2]: out[6:10]=tr*-c['a']*np.array([(K.T@s@L)[t[1],l[1]] for s in sig])
    elif a+b=='mM': out[:6]=-c['m']*S[:,g[1],f[1]]
    elif a+b=='Ml' and f[1]==g[2]: out[10:12]=c['1']*L[:,g[1]]
    elif a+b=='lm' and f[2]==g[1]: out[12:14]=-c['2']*(R.T@L)[:,f[1]]   # wbar_dn=R wbar^up
    else: return None if a+b in('Mm','mm','MM','lM','ml','tm','mt','Mt','tM') else out
    return out
G=np.zeros((14,14)); G[:6,:6]=np.eye(6)/(8*C);G[6:10,6:10]=np.eye(4)/2;G[10:12,12:14]=np.eye(2);G[12:14,10:12]=np.eye(2)
def allf(k): return [(k,i,A) for i in range(2) for A in range(4)] if k in 'lt' else [(k,A) for A in range(4)]
def scan(c,rd,orders=('llmM','lltt','ltlt','tttt','llll')):
    res={}
    for o in orders:
        n=bad=polebad=0; ratios=set()
        for F in it.product(*[allf(x) for x in o]):
            tot=sum(q(f) for f in F)
            if not np.allclose(tot,0): continue
            e12,e23=expo(F[0],F[1]),expo(F[1],F[2]); e34,e41=expo(F[2],F[3]),expo(F[3],F[0])
            t=[T(c,rd,F[0],F[1]),T(c,rd,F[2],F[3]),T(c,rd,F[1],F[2]),T(c,rd,F[3],F[0])]
            s_ch=t[0]@G@t[1]; t_ch=-t[2]@G@t[3]
            ps,pt=abs(e12+1)<1e-9,abs(e23+1)<1e-9
            if ps!=(abs(s_ch)>1e-9) or pt!=(abs(t_ch)>1e-9): polebad+=1
            if ps and pt:
                n+=1; r=s_ch/t_ch; ratios.add((round(r.real,6)+0.,round(r.imag,6)+0.)); bad+=abs(r-1)>1e-9
        res[o]=(n,bad,polebad,sorted(ratios))
    return res
def reading(lam='dn_up',th='up_dn',wbar='consistent',l=1,k=1,col=1):
    L=l*eps_dn_ud; K=k*ehat
    R=np.linalg.inv(L)*(1 if wbar=='consistent' else -1)
    return dict(L=L,K=K,R=R,E=L if lam=='dn_up' else L.T,F=K.T if th=='up_dn' else K,col=col)
if __name__=='__main__':
    printed={'ll':-C,'tt':-1,'a':-1,'m':-2j,'1':1j,'2':1j}
    print("PRINTED (4.11), all readings; ratio s-residue/t-residue must be 1")
    for lam,wb,l,k,col in it.product(['dn_up','up_dn'],['consistent','flipped'],[1,-1],[1],[1,-1]):
        r=scan(printed,reading(lam=lam,wbar=wb,l=l,k=k,col=col),('llmM','lltt','ltlt'))
        print(lam,wb,'l*k=%+d'%(l*k),'col=%+d'%col,{o:v[3] for o,v in r.items()})
    print("REPAIRED c_m=-2 (same as putting i in ll,tt,a) natural reading")
    rd=reading()
    fix=dict(printed,m=-2+0j); print(scan(fix,rd))
    fix2=dict(printed); fix2.update(ll=1j*C,tt=1j,a=1j); print(scan(fix2,rd))
    print('Billo-like all-i, C=1/8 g0=1, transposed colour, wbar_dn=(w^up)^dagger')
    print("NEGATIVE CONTROLS")
    for kk in ('ll','tt','m','1'):
        b=dict(fix);b[kk]=-b[kk]; print('flip',kk,{o:v[:2]+(v[3],) for o,v in scan(b,rd).items()})
    b=dict(fix);b['ll']*=1j;b['tt']*=-1j;print('chi hermitian violated proxy ll*=i,tt*=-i',{o:v[3] for o,v in scan(b,rd).items()})
