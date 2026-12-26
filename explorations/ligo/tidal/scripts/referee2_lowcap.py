"""Referee 2: least cap when the 2-sun star is on the FAR side of the jump (fast rule).
A: any gap (first family may end below 1.4). B: the first family must also hold a 1.4-sun star (true twins at 1.4).
N is 150 because too few steps outside a tiny core gives false gaps when the jump is below Seidov's limit.
For a given jump place, a bigger jump lowers the far branch's top, so take the least jump that opens the gap (A) or puts the far minimum at 1.4 (B)."""
from referee2_crit import *
def far(E,s,de,N=150,n=36):
    T=tail(E,s,de); h=E.h+np.geomspace(5e-4,1.,n); S=[T.star(x,1,N) for x in h]; S=[x for x in S if x]
    i=next((i for i,x in enumerate(S) if x['ok'] and i>0 and not S[i-1]['ok']),None)
    if i is None or S[0]['ok']: return None         # no gap at the jump
    j=i
    while j+1<len(S) and S[j+1]['ok']: j+=1
    return dict(lo=S[i-1]['M'],top=max(x['M'] for x in S[i:j+1]),S=S[i:j+1])
def top(model,nt,s,dh1,B,info=False):
    E=EOS(model,nt)
    if dh1>0: E.css(s,h1=E.h+dh1)
    a=E.star(E.h)['M']
    if B and a<1.4 or a>=2.6: return -1
    # least jump: bisect on 'gap exists' (A) or 'gap and far minimum<=1.4' (B)
    good=lambda de:(lambda r: r is not None and r['lo']<=1.4)(far(E,s,de))
    G=np.geomspace(.42*E.e,6*E.e,20); k=next((i for i,g in enumerate(G) if good(g)),None)
    if k is None: return -1
    lo,hi=(G[k-1] if k else G[0]*.5),G[k]
    for _ in range(9):
        c=sqrt(lo*hi); lo,hi=(lo,c) if good(c) else (c,hi)
    r=far(E,s,hi)
    if info:
        T=tail(E,s,hi); M=[x['M'] for x in r['S']]; i=next(i for i in range(len(M)) if M[i]>=1.4)
        q=[x for x in r['S']]; w=(1.4-M[i-1])/(M[i]-M[i-1]) if i else 0; lam=exp((1-w)*log(q[i-1]['Lam'])+w*log(q[i]['Lam'])) if i else q[i]['Lam']
        return dict(jump_star_M=a,de_over_e=hi/E.e,seidov=.5+1.5*E.p/E.e,far_lo=r['lo'],far_top=r['top'],Lam14=lam,R14=(1-w)*q[i-1]['R']+w*q[i]['R'] if i else q[i]['R'],pt=E.p,et=E.e)
    return r['top'] if r['top']>=1.4 else -1
def least(model,nt,B,M0=2.):
    D=np.linspace(0,.25,11) if B else [0.,.01,.03]
    f=lambda s:max(((top(model,nt,s,d,B),d) for d in D))
    if f(1.)[0]<M0: return None,None
    a,b=.15,1.;d=0
    for _ in range(9):
        c=.5*(a+b);t=f(c);a,b,d=(a,c,t[1]) if t[0]>=M0 else (c,b,d)
    return b,top(model,nt,b,d,B,True)
if __name__=='__main__':
    B=sys.argv[1]=='B'
    for nt in map(float,sys.argv[3].split(',')):
        for m in sys.argv[2].split(','):
            s,i=least(m,nt,B); print(sys.argv[1],m,nt,'least cap',s and round(s,3),i and {k:round(float(v),3) for k,v in i.items()},flush=True)
