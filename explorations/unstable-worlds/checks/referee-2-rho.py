"""Referee 2. Exact symbolic proof of the formulas for rho(u). Needs python-flint. No fitting, no sampling, no finite fields.
   python -B referee-2-rho.py 1        the bound -4        python -B referee-2-rho.py 89/80        the margin -4.45
  rho_s = det( s + m^2 L^2/4 ) on the 12 modes, s=1 (bound -4) and s=89/80 (-4.45).
Step 1: det(s m4 + P) as a polynomial in A1,A2,A3,f1,f2, by Laplace expansion over column subsets.
Step 2: put in f1^2,f1 f2,f2^2 and reduce in Q[u][X1,X2,X3]/(X_i the roots of the cubic): what is left has no X in it, so it is rho(u)."""
import importlib.util,os,sys,time
from flint import fmpq_mpoly_ctx,fmpq,fmpq_poly,fmpz_poly,fmpz,Ordering
def load(n):
    s=importlib.util.spec_from_file_location(n.replace('-','_'),os.path.join(os.path.dirname(os.path.abspath(__file__)),n+'.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
mx=load('referee-2-matrix'); o=mx.o
CTX=fmpq_mpoly_ctx.get(('a','b','c','f','g'),Ordering.lex)
def topoly(p): return CTX.from_dict({k:fmpq(v.numerator,v.denominator) for k,v in p.items()})
def det_poly(P,s):
    """det(s*m4+P) = poly / A^e ; returns poly (flint) and e=(e1,e2,e3)"""
    n=len(P); M=[[o.add(P[i][j],o.sc(o.m4,s)) if i==j else P[i][j] for j in range(n)] for i in range(n)]; e=[0,0,0]
    for side in (0,1):                                   # clear denominators by rows, then take common factors out by columns
        for i in range(n):
            L=[M[i][j] if side==0 else M[j][i] for j in range(n)]; mn=[min(k[q] for x in L for k in x) for q in range(3)]
            for q in range(3): e[q]-=mn[q]
            f=o.mon(-mn[0],-mn[1],-mn[2],0,0)
            for j in range(n):
                if side==0: M[i][j]=o.mul(M[i][j],f)
                else: M[j][i]=o.mul(M[j][i],f)
    M=[[topoly(x) for x in r] for r in M]; lev={0:CTX.constant(1)}
    rows=sorted(range(n),key=lambda i:sum(len(x.to_dict()) for x in M[i])); sg=mx.o.psign(rows)
    for r in rows:
        nx={}
        for S,v in lev.items():
            for j in range(n):
                if S>>j&1 or not M[r][j]: continue
                t=v*M[r][j]; 
                if bin(S>>(j+1)).count('1')%2: t=-t
                T=S|1<<j; nx[T]=nx[T]+t if T in nx else t
        lev={k:v for k,v in nx.items() if v}
    return sg*lev[(1<<n)-1],e
# ---- the algebra Q[u][X1,X2,X3], X_i=d(u) A_i with A1+A2+A3=1, basis X1^i X2^j, i<3, j<2
u=fmpz_poly([0,1]); d=108*(u-48)*(u**2+512)              # d e2 and d e3 are polynomials
E1=d; E2=27*(u-48)*(u**2-8*u+720)*d; E3=2*(u-26)*(u**2-88*u+2800)*d**2     # e1,e2,e3 of the X_i
O=fmpz_poly([0])
def red(c):
    """c: dict (i,j)->poly, reduce with X2^2=-X2(X1-E1)-(X1^2-E1 X1+E2), X1^3=E1 X1^2-E2 X1+E3"""
    c={k:v for k,v in c.items() if v!=0}
    while True:
        k=next((k for k in c if k[1]>1),None)
        if k is None: k=next((k for k in c if k[0]>2),None)
        if k is None: return c
        v=c.pop(k); i,j=k
        if j>1: L=[((i+1,j-1),-v),((i,j-1),v*E1),((i+2,j-2),-v),((i+1,j-2),v*E1),((i,j-2),-v*E2)]
        else: L=[((i-1,j),v*E1),((i-2,j),-v*E2),((i-3,j),v*E3)]
        for q,x in L:
            y=c.get(q,O)+x
            if y!=0: c[q]=y
            else: c.pop(q,None)
def am(x,y):
    r={}
    for k,v in x.items():
        for l,t in y.items(): q=(k[0]+l[0],k[1]+l[1]); r[q]=r.get(q,O)+v*t
    return red(r)
def aa(x,y):
    r=dict(x)
    for k,v in y.items(): r[k]=r.get(k,O)+v
    return {k:v for k,v in r.items() if v!=0}
X1={(1,0):fmpz_poly([1])}; X2={(0,1):fmpz_poly([1])}; X3={(0,0):E1,(1,0):fmpz_poly([-1]),(0,1):fmpz_poly([-1])}; UN={(0,0):fmpz_poly([1])}
PW={}
def power(i,n):
    if n==0: return UN
    if (i,n) not in PW: PW[i,n]=am(power(i,n-1),(X1,X2,X3)[i])
    return PW[i,n]
def evalA(terms):
    """sum of coefficient*A1^i A2^j A3^k (all exponents >=0, one total degree) at A=X"""
    by={}
    for (i,j,k),c in terms.items(): by.setdefault(k,{}).setdefault(j,{})[i]=c
    r={}
    for k,B in by.items():
        s={}
        for j,C in B.items():
            t={}
            for i,c in C.items(): t=aa(t,{q:v*c for q,v in power(0,i).items()})
            s=aa(s,am(t,power(1,j)))
        r=aa(r,am(s,power(2,k)))
    return r
def lau(p):                                              # Laurent dict -> value at X times (X1X2X3)^k, and k
    k=max([0]+[-x for t in p for x in t[:3]]); assert all((9*v).denominator==1 for v in p.values()); return evalA({(t[0]+k,t[1]+k,t[2]+k):fmpz(int(9*v)) for t,v in p.items()}),k   # 9 times p
def rho(P,s,say=False):
    t=time.time(); D,e=det_poly(P,s); D={tuple(int(x) for x in k):c for k,c in D.to_dict().items()}
    q=[min(k[i] for k in D) for i in range(3)]; e=[e[i]-q[i] for i in range(3)]; L=fmpz(1)
    for c in D.values(): L=L.lcm(c.q)
    if say: print('  determinant: %d terms, denominator A^%s, common factor A^%s, %.0fs'%(len(D),e,q,time.time()-t),flush=True)
    by={}
    for k,c in D.items(): by.setdefault(k[3:],{})[tuple(k[i]-q[i] for i in range(3))]=(c*L).p
    q1,k1=lau(mx.Q1); q2,k2=lau(mx.Q2); q3,k3=lau(mx.Q3); assert k1==k2==k3==1          # q_i = 9 X1X2X3 * (flux square)
    fm=max((a+b)//2 for a,b in by); tot={}; pq={}
    def pwr(nm,q,n):
        if n==0: return UN
        if (nm,n) not in pq: pq[nm,n]=am(pwr(nm,q,n-1),q)
        return pq[nm,n]
    for (a,b),T in by.items():
        assert (a+b)%2==0; x=evalA(T)
        if a%2: x=am(x,q3)
        x=am(am(x,pwr(1,q1,a//2)),pwr(2,q2,b//2)); tot=aa(tot,am(x,{(0,0):(9*E3)**(fm-(a+b)//2)}))
    K=max(0,*e); tot=am(am(tot,power(0,K-e[0])),am(power(1,K-e[1]),power(2,K-e[2])))   # det = tot/(L (9 E3)^fm E3^K)
    M4=o.sc(o.add(o.add(*o.ricci()[:2]),o.ricci()[2]),mx.Fr(1,3)); mv,mk=lau(M4); assert mk==1      # m4=(R11+R33+R55)/3 on shell
    assert not mx.onshell(o.add(M4,o.m4,-1)); assert set(mv)=={(0,0)}
    assert set(tot)=={(0,0)},'X does not drop out'
    # every m^2/m4 has weight 0, so the scale d drops out of the ratio
    num=fmpq_poly(tot[0,0])*fmpq_poly((9*E3)**12); den=fmpq_poly((9*E3)**fm*E3**K)*fmpq_poly(mv[0,0]**12)*fmpq(L); return num,den
def variations(c):
    c=[x for x in c if x!=0]; return sum((a>0)!=(b>0) for a,b in zip(c,c[1:]))
if __name__=='__main__':
    t=time.time(); s=mx.Fr(sys.argv[1]) if len(sys.argv)>1 else mx.Fr(1); S,K,free,left,P,MK=mx.twelve()
    num,den=rho(P,s,True); print('s=',s,'no X left in the numerator, so the determinant is a function of u alone, %.0fs'%(time.time()-t),flush=True)
    r1=load('referee-1-flag8'); N,D=r1.NUM[{'1':'4','89/80':'4.45'}[str(s)]]; v=fmpq_poly([0,1])
    ref=fmpq_poly([fmpq(c,D) for c in N[::-1]]); rd=(v-48)**7*(v**2-16*v+928)**12
    print('rho_s equals referee 1\'s formula, as an identity in Q(u):',num*rd==ref*den); q,r=divmod(ref,v**2+512); print('numerator divisible by u^2+512:',r==0,'| degree',ref.degree())
    print('rho_s(8) =',ref(fmpq(8))/rd(fmpq(8)),'| limit u->infinity =',ref.leading_coefficient())
    y=fmpq_poly([58,1]); a=ref(y); print('u=58+y, y>=0: sign changes in the numerator',variations(a.coeffs()),' all coefficients negative:',all(c<0 for c in a.coeffs()))
    n=ref.degree(); a=sum((c*fmpq_poly([8,14])**i*fmpq_poly([1,1])**(n-i) for i,c in enumerate(ref.coeffs())),fmpq_poly([0]))
    print('u=(8+14y)/(1+y), y>=0: sign changes',variations(a.coeffs()),' all coefficients positive:',all(c>0 for c in a.coeffs()),'%.0fs'%(time.time()-t))
