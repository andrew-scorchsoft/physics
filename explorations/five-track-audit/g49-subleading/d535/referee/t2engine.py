"""Own lower transgression T2 for [D,Y,W,N], N=c e^-phi Delta-bar S (weight 1, pair <O N>=1/(x-n)^2),
and the leading cubic one-form <B  V Yb  mu  N*  X>.  Same literal method as engine.py."""
from engine import *
def corrON(tok):
    odd=[t for t in tok if t[0][0]!='q']; RK=dict(RANK,N=5.5)
    s=psign([RK[t[0]] for t in odd]); g=lambda k:[t[1] for t in tok if t[0]==k]
    b,c,e,x=g('b'),g('c'),g('e'),g('x'); P,N=g('q+2'),g('q-2')
    assert len(c)-len(b)==3 and len(e)==len(x) and len(P)==len(N)
    o,n=g('O')[0],g('N')[0]; r=prodform(b,c)*prodform(e,x)*s/(o-n)**2
    for a in P: r*=(a-o)**2*(a-n)**2
    for y in N: r/=(y-o)**2*(y-n)**2
    for i in range(len(P)):
        for y in N: r*=(P[i]-y)**4
    return r
def word4(P):
    d,y,x,n=P['D'],P['Y'],P['X'],P['N']
    return [(A(s)/H2/H,[('c',d,'D'),('c',d+H,'D1'),('e',d),('c',y,'Y'),('x',y+s*H),('q-2',y),('c',x,'X'),('O',x),('c',n,'N'),('N',n)]) for s in (1,-1)]
def T2(P,v,ps,refs='YX'):
    """<B Xi [D Y W N] X2>, moving the two PCOs to refs one after the other"""
    t=insertB(word4(P),v); pos=list(ps); ref=[P[k]+EPS*(1+i) for i,k in enumerate(refs)]; tot=A(0)
    for i in (0,1):
        for c0,tk in t:
            for l in Xi(pos[i],ref[i]):
                for q in X2(pos[1-i]): tot+=c0*l[0]*q[0]*corrON(l[1]+[k[:2] for k in tk]+q[1])
        pos[i]=ref[i]
    return tot
def leading(z,b,r,n,v,p):
    """<B V Yb mu N* X2(p)>, N*=c dc O at n : the elementary disk of Lambda's vertex operator, mu and the W slot"""
    t=[(A(s)/H2/H,[('c',z,'Z'),('J',z),('c',b,'B'),('x',b+s*H),('q-2',b),('c',r,'R'),('M',r),('c',n,'X'),('c',n+H,'X1'),('O',n)]) for s in (1,-1)]
    vv=dict(v); tot=A(0)
    for c0,t_ in t:
        for i,k in enumerate(t_):
            if k[0]=='c':
                f=vv.get('X',0) if k[2]=='X1' else vv.get(k[2],0)
                if isinstance(f,int) and f==0: continue
                par=sum(1 for m in t_[:i] if m[0][0]!='q')
                for q in X2(p): tot+=c0*f*(-1)**par*q[0]*corr([m[:2] for j,m in enumerate(t_) if j!=i]+q[1])
    return tot
