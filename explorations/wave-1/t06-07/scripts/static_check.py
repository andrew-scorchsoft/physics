"""Second, independent implementation: pure Python, exact fractions, no C++ and no shared code with tides.py.
Static diagonal metrics  -e^{2a}dt^2 + e^{2b}dy^2 + e^{2k}(dtheta^2+sin^2 dphi^2),  A=A_t dt,  about extremal RN (r_h=1).
Written with electric Weyl matrix Q and electric field E:  S=-E.E, trW+W+=4 trQ^2, F+W+F+=-2 E.Q.E, F+WWF+=-4 E.QQ.E.
Computes the obstruction residue (even tide, regular mode against singular mode) divided by int P_l^2, for any rational l."""
from fractions import Fraction as Fr
L=4
class S:  # series y^v * sum_n y^n, multilinear in s,t,e; mask m carries y^(X[m])
    X=[Fr(0)]*8
    __slots__=('v','a')
    def __init__(s,v,a): s.v=v; s.a=a
    @staticmethod
    def c(x,v=0): return S(v,{0:[Fr(x)]+[Fr(0)]*(L-1)})
    def __add__(s,o):
        if not isinstance(o,S): o=S.c(o)
        if not s.a: return o
        if not o.a: return s
        v=min(s.v,o.v); r={}
        for z in (s,o):
            d=z.v-v
            for m,c in z.a.items():
                q=r.setdefault(m,[Fr(0)]*L)
                for i in range(L-d): q[i+d]+=c[i]
        return S(v,r)
    __radd__=__add__
    def __neg__(s): return s*-1
    def __sub__(s,o): return s+(o*-1)
    def __mul__(s,o):
        if not isinstance(o,S): return S(s.v,{m:[x*o for x in c] for m,c in s.a.items()}) if o else S(0,{})
        r={}
        for m,c in s.a.items():
            for n,d in o.a.items():
                if m&n: continue
                q=r.setdefault(m|n,[Fr(0)]*L)
                for i in range(L):
                    if c[i]:
                        for j in range(L-i): q[i+j]+=c[i]*d[j]
        return S(s.v+o.v,r)
    __rmul__=__mul__
    def dy(s): return S(s.v-1,{m:[(S.X[m]+s.v+i)*x for i,x in enumerate(c)] for m,c in s.a.items()})
    def f(s,coef,N):  # sum coef(n) (s-1)^n , s=1+small, valuation 0
        u=s+S.c(-1); r=S.c(coef(0)); t=S.c(1)
        for n in range(1,N): t=t*u; r=r+t*coef(n)
        return r
    def at(s,m,i): 
        if m not in s.a: return Fr(0)
        assert i-s.v<L,'precision'; return s.a[m][i-s.v] if i>=s.v else Fr(0)
def powr(z,n):
    def co(k):
        r=Fr(1)
        for j in range(k): r=r*(n-j)/(j+1)
        return r
    return z.f(co,L+4)
def log(z): return z.f(lambda k: Fr(0) if k==0 else Fr((-1)**(k+1),k),L+4)
x=S(0,{0:[Fr(1),Fr(1)]+[Fr(0)]*(L-2)})
def fields(l,c,modes):
    """modes: mask -> (l or 0, (P,P'), dict H0,H2,K,a). Returns a,b,k derivative data, field strength, density."""
    H={n:[S(0,{0:[Fr(0)]*L}) for _ in range(3)] for n in ('H0','H2','K','a')}
    for m,(lm,(P,Pc),f) in modes.items():
        Pcc=(2*c*Pc-lm*(lm+1)*P)/(1-c*c)
        for n in f:
            for i,w in enumerate((P,Pc,Pcc)): H[n][i]=H[n][i]+S(0,{m:[w*z for z in f[n]]})
    def ln(n):  # half log(1+H) with c-derivatives
        z=S.c(1)+H[n][0]; iv=powr(z,-1); g=H[n][1]*iv; return log(z)*Fr(1,2),g*Fr(1,2),(H[n][2]*iv-g*g)*Fr(1,2),z
    xi=powr(x,-1); yi=S.c(1,-1); A,B,K=ln('H0'),ln('H2'),ln('K'); d=dict()
    ay=A[0].dy()+yi-xi; by=B[0].dy()-yi+xi; ky=K[0].dy()+xi
    # e^{-2b}=y^2/(x^2(1+H2)), e^{-2k}=1/(x^2(1+K)), e^{-2a}=x^2/(y^2(1+H0))
    X2=xi*xi; e2b=S.c(1,2)*X2*powr(B[3],-1); e2k=X2*powr(K[3],-1); e2a=S.c(1,-2)*x*x*powr(A[3],-1)
    s2=1-c*c
    ayy,byy,kyy=ay.dy(),by.dy(),ky.dy()
    N11=e2b*(ayy+ay*ay-ay*by)+e2k*(A[1]*B[1])*s2
    N22=e2k*((A[2]+A[1]*A[1]-A[1]*K[1])*s2-A[1]*c)+e2b*(ky*ay)
    n12=(A[1].dy()+ay*A[1]-B[1]*ay-ky*A[1])          # times -sin e^{-b-k}
    P11=e2b*(kyy+ky*ky-ky*by)+e2k*(B[1]*(K[1]*s2-S.c(c)))
    P22=e2k*(K[2]*s2-K[1]*(2*c)-S.c(1))+e2b*(ky*ky)
    p12=(K[1].dy()-B[1]*ky)
    T=e2b*(ay*ky)+e2k*(A[1]*K[1]*s2-A[1]*c)
    G=(e2b*(kyy+ky*ky-by*ky)+e2k*((B[2]+B[1]*B[1]-K[1]*B[1])*s2-B[1]*c))*-1
    # G: Gauss curvature of the (y,theta) surface
    R00=N11+N22+T; R11=(N11+P11)*-1+G; R22=(N22+P22)*-1+G; R33=(P11+P22+T)*-1; r12=(n12+p12)*-1
    R=R11+R22+R33-R00; h=Fr(1,2)
    q=lambda Rij,Ric: Rij+(Ric-R00)*h-R*Fr(1,6)
    Q11,Q22,Q33,q12=q(N11,R11),q(N22,R22),q(T,R33),n12+r12*h
    w=e2b*e2k*s2  # (sin e^{-b-k})^2
    At=S(1,xi.a)+S(1,H['a'][0].a); Ey=At.dy(); Ec=S(1,H['a'][1].a)
    E1=Ey*Ey*e2a*e2b; E2=Ec*Ec*e2a*e2k*s2; e12=Ey*Ec*e2a  # E1*E2 cross = e12 * (-sin e^{-b-k})
    EE=E1+E2; dens=x*x*powr(A[3],h)*powr(B[3],h)*K[3]
    q2=q12*q12*w
    out=dict(S0=R+EE*2, SS=EE*EE, WFF=(E1*Q11+E2*Q22+e12*q12*w*2)*-2, trQ2=(Q11*Q11+Q22*Q22+Q33*Q33+q2*2)*4,
      WWF=((Q11*Q11+q2)*E1+(Q22*Q22+q2)*E2+(Q11+Q22)*q12*e12*w*2)*-4, S=EE*-1)
    eqs=[R00-EE,R11+E1*2-EE,R22+E2*2-EE,R33-EE,r12+e12*2,None]
    return out,eqs,dens
def tower(o,n):  # f(S)=S^n
    s=o['S']; p=lambda j:(S.c(1) if j<=0 else s if j==1 else s*p(j-1))
    r=p(n+1)*-2
    if n>=1: r=r+p(n-1)*o['trQ2']*Fr(n,2)
    if n>=2: r=r+p(n-2)*o['WWF']*(n*(n-1))
    return r
OPS={'WFF':lambda o:o['WFF'],'SS':lambda o:o['SS'],'SWW':lambda o:o['S']*o['trQ2'],'FWWF':lambda o:o['WWF'],'SSS':lambda o:o['S']*o['S']*o['S'],
     'tower n=1':lambda o:tower(o,1),'tower n=2':lambda o:tower(o,2),'tower n=3':lambda o:tower(o,3)}
def solve(M,order):
    M=[r[:] for r in M]; piv={}; row=0
    for c in order:
        k=next((i for i in range(row,len(M)) if M[i][c]),None)
        if k is None: continue
        M[row],M[k]=M[k],M[row]; iv=1/M[row][c]; M[row]=[z*iv for z in M[row]]
        for i in range(len(M)):
            if i!=row and M[i][c]: f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[row])]
        piv[c]=row; row+=1
    return M,piv
NM=['H0','H2','K','a']
def unit(n): return [Fr(int(i==n)) for i in range(L)]
def mode(l,e):
    """GR static mode starting at relative order y^e, from the Einstein equations (including theta-theta minus phi-phi)."""
    S.X=[Fr(0),Fr(e)]+[Fr(0)]*6; cols=[]
    for n in range(L):
        for nm in NM:
            col=[]
            for c in (Fr(1,3),Fr(-2,5)):
                _,eq,_=fields(l,c,{1:(l,(Fr(2),Fr(3)),{nm:unit(n)})})
                for q,v in zip(eq,(0,0,0,0,-1)): col+=[q.at(1,v+i) for i in range(L-1)]
            cols.append(col)
    M=[list(r) for r in zip(*cols)]; nc=len(cols); R,piv=solve([r for r in M if any(r)],range(nc-1,-1,-1)); fr=[c for c in range(4) if c not in piv]
    assert len(fr)==1,(l,e,fr); v=[Fr(0)]*nc; v[fr[0]]=Fr(1)
    for c,r in piv.items(): v[c]=-R[r][fr[0]]
    return {nm:[v[4*n+i] for n in range(L)] for i,nm in enumerate(NM)}
def background(op):
    un=[(nm,n) for n in range(L-1) for nm in ('H0','H2','a') if (nm,n)!=('H0',0)]; rows=[]; c=Fr(1,3); one=(Fr(1),Fr(0))
    for n in range(L-1):
        for nm in NM:
            S.X=[Fr(0)]*8; S.X[2]=S.X[3]=Fr(-1-n); t={2:(0,one,{nm:unit(0)})}; o,_,d=fields(0,c,t); src=(op(o)*d).at(2,n); r=[]
            for um,k in un: o,_,d=fields(0,c,{**t,1:(0,one,{um:unit(k)})}); r.append((o['S0']*d).at(3,n))
            rows.append(r+[-src])
    R,piv=solve(rows,range(len(un))); assert all(z[-1]==0 for z in R[len(piv):]); g={nm:[Fr(0)]*L for nm in ('H0','H2','a')}
    for i,(nm,n) in enumerate(un):
        if i in piv: g[nm][n]=R[piv[i]][-1]
    return g
def residue(l,op,g1,reg,sing,er,es,c=Fr(1,3)):
    X=[Fr(0)]*8
    for m in range(8): X[m]=(er if m&1 else 0)+(es if m&2 else 0)
    S.X=X; i0=int(-1-er-es); v=[]
    for p1 in ((1,0),(0,1)):
        for p2 in ((1,0),(0,1)):
            P1,P2=tuple(map(Fr,p1)),tuple(map(Fr,p2)); m={1:(l,P1,reg),2:(l,P2,sing)}
            o,_,d=fields(l,c,m); r=(op(o)*d).at(3,i0); o,_,d=fields(l,c,{**m,4:(0,(Fr(1),Fr(0)),g1)}); v.append(r+(o['S0']*d).at(7,i0))
    A,B1,B2,C=v; lam=l*(l+1); x3=-(B1+B2)/(2*lam*c); x2=(C-2*c*c*x3)/(1-c*c); x1=A-lam*lam*x3
    return x1+lam*x2+lam*(lam-1)*x3
if __name__=='__main__':
    import time; t=time.time()
    bg={k:background(f) for k,f in OPS.items()}
    for l in (Fr(2),Fr(3),Fr(22,7)):
        Ur,Us,Vr,Vs=mode(l,l-1),mode(l,-l),mode(l,l+1),mode(l,-l-2)
        for nm,(r,s,a,b) in {'U shift':(Ur,Us,l-1,-l),'V shift':(Vr,Vs,l+1,-l-2),'log U->V':(Ur,Vs,l-1,-l-2)}.items():
            print(l,nm,{k:str(residue(l,f,bg[k],r,s,a,b)*2/(2*l+1)) for k,f in OPS.items()},round(time.time()-t,1))
