"""Referee's own free-field engine.  Independent of ../row/beta.py: no Cauchy determinants, no velocity rows.
Elementary correlators are bosonised product formulas; an antighost is a literal b(w) with the finite pole
contour around every external puncture done by residue (signs are tested by Omega=d beta in check_exact.py);
d c, d xi and the split e^{2phi} branch are literal point-splits at 230 digits; small Hilbert space = large one
with an extra xi at infinity.  Ordered word: B..B Xi [V Yb D Y W mu] X..X,
V=cJ, Yb=c dxi e^-2phi, D=c dc eta, Y=c dxi e^-2phi, W=cO, mu=cM.   All points finite (no stripping of mu)."""
import flint, itertools
flint.ctx.dps=230
A=flint.acb
def C(x,y=0): return A(str(x),str(y))
H=A('1e-24'); H2=2*H
RANK={'b':0,'c':1,'e':2,'x':3,'J':4,'O':5,'M':6}
def psign(r):
    s=1
    for i in range(len(r)):
        for j in range(i): s=-s if r[j]>r[i] else s
    return s
def prodform(u,v):
    """<u..u v..v>: product over (u_i-u_j)(v_i-v_j)/(u_i-v_j)"""
    n=A(1);d=A(1)
    for L in (u,v):
        for i in range(len(L)):
            for j in range(i+1,len(L)): n*=L[i]-L[j]
    for a in u:
        for b in v: d*=a-b
    return n/d
def corr(tok,G=None):
    """tok: list of (kind,pos); kinds b c e x J O M (odd), q+2 q-2 (even). G=(a,p): matter pair e^phi G(a) e^phi G(p)."""
    odd=[t for t in tok if t[0][0]!='q']
    s=psign([RANK[t[0]] for t in odd]); g=lambda k:[t[1] for t in tok if t[0]==k]
    b,c,e,x=g('b'),g('c'),g('e'),g('x')
    if len(c)-len(b)!=3 or len(e)!=len(x): return A(0)
    P,N=g('q+2'),g('q-2')
    if 2*len(P)-2*len(N)+(2 if G else 0)!=0: return A(0)   # J,O,M carry -2 in total; background -2
    r=prodform(b,c)*prodform(e,x)*s
    z,w,m=g('J')+[None],g('O')+[None],g('M')+[None]; z,w,m=z[0],w[0],m[0]
    r/=(z-w)*(z-m)*(w-m)
    for a in P: r*=(a-z)*(a-w)**2*(a-m)
    for y in N: r/=(y-z)*(y-w)**2*(y-m)
    for i in range(len(P)):
        for j in range(i): r/=(P[i]-P[j])**4
        for y in N: r*=(P[i]-y)**4
    for i in range(len(N)):
        for j in range(i): r/=(N[i]-N[j])**4
    if G:
        a,p=G; T=(a-z)*(p-m)+(p-z)*(a-m)
        # 4 ND directions: twisted boson x spin-field fermion; 6 DD directions: free boson x spin-field fermion.  e^phi,G odd: -
        r*=-((a-w)*(p-w)*4*T+(a-z)*(a-m)*(p-w)**2+(p-z)*(p-m)*(a-w)**2)/(a-p)**4
        for g_ in G:
            for q in P: r/=(g_-q)**2
            for y in N: r*=(g_-y)**2
    return r
# a 'dressed' word is a sum of (coef,[tokens]) ; c tokens carry the index of the puncture they belong to
def word(P):
    """external string as list of terms; each token (kind,pos,owner,isderiv)"""
    z,b,x,d,y,r=[P[k] for k in 'ZBXDYR']; T=[]
    for s1 in (1,-1):
        for s2 in (1,-1):
            t=[('c',z,'Z'),('J',z),('c',b,'B'),('x',b+s1*H),('q-2',b),('c',d,'D'),('c',d+H,'D1'),('e',d),
               ('c',y,'Y'),('x',y+s2*H),('q-2',y),('c',x,'X'),('O',x),('c',r,'R'),('M',r)]
            T.append((s1*s2/(H2*H2)/H,t))
    return T       # c(d)c(d+H)/H = c dc(d)
def insertB(terms,v):
    """residue of  sum_i oint_i v_i(w) b(w)  placed at the far left. v_D(w)=v_D+L(w-D)"""
    out=[]
    for c0,t in terms:
        par=0
        for i,k in enumerate(t):
            if k[0]=='c' and len(k)>2:
                o=k[2]; f=v.get(o,0) if o!='D1' else v.get('D',0)+v.get('L',0)*H
                if not (isinstance(f,int) and f==0): out.append((c0*f*(-1)**par,t[:i]+t[i+1:]))
            if k[0][0]!='q': par+=1
    return out
def X2(a):
    """-(1/4)[2 eta'(a) + d_a] eta(A) b(a) e^{2phi}(a), literal split"""
    o=[]
    for s in (1,-1): o+= [(-A(s)/(4*H2)*2,[('e',a+s*H),('b',a),('q+2',a)]),(-A(s)/(4*H2),[('e',a),('b',a+s*H),('q+2',a+s*H)])]
    return o
def Xn(p): return [(A(s)/H2,[('c',p),('x',p+s*H)]) for s in (1,-1)]
def ev(terms,pcos,left=((1,[]),),G=None,coef=1):
    s=A(0)
    for (c0,t) in terms:
        for l in left:
            for X in itertools.product(*pcos):
                c=c0*l[0]
                tt=list(l[1])+[k[:2] for k in t]
                for q in X: c=c*q[0]; tt=tt+q[1]
                s+=c*corr(tt,G)
    return s*coef
def Xi(to,fr): return [(A(1),[('x',to)]),(A(-1),[('x',fr)])]
def dXi(p): return [(A(s)/H2,[('x',p+s*H)]) for s in (1,-1)]
def kern(P,vs,left,a,p):
    """<B_v1 B_v2 left word X2(a)X2(p)>"""
    t=word(P)
    for v in reversed(vs): t=insertB(t,v)
    return ev(t,[X2(a),X2(p)],left)
EPS=A('1e-15')
def beta(P,vs,ps,refs='BYX'):
    pos=list(ps); tot=A(0); ref=[P[k]+EPS*(1+i) for i,k in enumerate(refs)]
    for i in range(3):
        o=[j for j in range(3) if j!=i]; tot+=kern(P,vs,Xi(pos[i],ref[i]),pos[o[0]],pos[o[1]]); pos[i]=ref[i]
    return tot
def Omega(P,vs,ps,dps):
    """three-form on three directions; dps[i][j]=velocity of PCO j in direction i. returns (bbb part, dp part)"""
    t=word(P)
    for v in reversed(vs): t=insertB(t,v)
    h=A(0)
    for i in range(3):
        o=[j for j in range(3) if j!=i]
        h+=ev(t,[X2(ps[o[0]]),X2(ps[o[1]]),Xn(ps[i])])
        h+=ev(t,[X2(ps[i])],G=(ps[o[0]],ps[o[1]]),coef=A(1)/4)
    d=A(0)
    for k,sg in ((0,1),(1,-1),(2,1)):        # dp(e_k) ^ bb(e_i,e_j)
        rest=[vs[i] for i in range(3) if i!=k]
        for j in range(3):
            o=[m for m in range(3) if m!=j]
            d+=sg*dps[k][j]*kern(P,rest,dXi(ps[j]),ps[o[0]],ps[o[1]])
    return h,d
