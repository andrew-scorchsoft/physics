"""D403 mixed xi^2 disk: independent determinants and exact SWY sewn chart."""
import sympy as S
import mpmath as mp
import itertools
R=S.Rational
z,Z,u,p,y,s,alpha=S.symbols('z Z u p y s alpha', positive=True)
eps=S.symbols('e0:8')
# Each field is sector, kind, coordinate, q (phi only).
def f(t,x,q=0): return ('bc' if t in 'bc' else 'ex' if t in 'ex' else 'phi' if t=='P' else 'm',t,S.sympify(x),q)
def odd(v): return v[1]!='P' or v[3]%2!=0
def parity_order(fs,keys):
    return (-1)**sum(odd(fs[i]) and odd(fs[j]) and keys[fs[i][0]]>keys[fs[j][0]] for i in range(len(fs)) for j in range(i+1,len(fs)))
def wick_minor(fs,ann,cre,zero):
    a=[v[2] for v in fs if v[1]==ann]; c=[v[2] for v in fs if v[1]==cre]
    if len(c)!=len(a)+len(zero): return S.S(0)
    inv=sum(v[1]==cre and w[1]==ann for i,v in enumerate(fs) for w in fs[i+1:])
    def entry(v,coord):
        # c/xi derivative coordinates are independent, so differentiate the
        # relevant row or column before the determinant, not a giant polynomial.
        for e in eps[:4]:
            if any(x.has(e) for x in coord): v=S.diff(v,e).subs(e,0)
        return v
    rows=[[entry(1/(i-j),(i,j)) for j in c] for i in a]+[[entry(j**k,(j,)) for j in c] for k in zero]
    return (-1)**(inv+len(a)*(len(a)-1)//2)*S.Matrix(rows).det(method='domain-ge')
def correlator(fs):
    fs=[f('x',0+u)]+fs  # large-Hilbert zero-mode insertion
    out=parity_order(fs,{'bc':0,'ex':1,'phi':2,'m':3})
    # bc normalization <c1 c2 c3>=z12 z13 z23, and one constant xi zero mode.
    out*=wick_minor([i for i in fs if i[0]=='bc'],'b','c',[2,1,0])
    out*=wick_minor([i for i in fs if i[0]=='ex'],'e','x',[0])
    ph=[i for i in fs if i[0]=='phi']
    if sum(v[3] for v in ph)!=-2: return 0
    for a,b in itertools.combinations(ph,2): out*=(a[2]-b[2])**(-a[3]*b[3])
    m=[v[2] for v in fs if v[0]=='m']
    if len(m)!=2:return 0
    return out*(-1/(m[0]-m[1]))
def E(x,i):return [f('c',x),f('c',x+eps[i]),f('P',x,-2),f('x',x+eps[i+1])]
def Y(x,i):return [f('c',x),f('P',x,-2),f('x',x+eps[i])]
def A(x):return [f('c',x),f('e',x)]
def Ys(x,i):return [f('c',x),f('c',x+eps[i]),f('e',x)]
def W(x):return [f('c',x),f('P',x,-1),f('m',x)]
def Wg(x):return [f('e',x),f('P',x,1),f('m',x)]
def diffexpr(v,n):
    if not v:return S.S(0)
    v=S.cancel(v)
    for i in n:
        if i>=4:v=S.cancel(S.diff(v,eps[i]).subs(eps[i],0))
    return S.cancel(v)
def PCO(x): # only +2 allowed here. SWY A.28; derivative of product is essential
    return [(-R(1,4),[f('P',x,2),f('e',x+eps[4]),f('b',x)], [4]),
            (-R(1,4),[f('P',x+eps[4],2),f('e',x+eps[4]),f('b',x+eps[4])], [4])]
def cfun(fs,n,coeff=1):return coeff*diffexpr(correlator(fs),n)
def atinf(v):return S.factor(S.limit(S.cancel(v),Z,S.oo))
def legs(v,pts):
    v=S.factor(z*v)
    c0=S.residue(v,z,0)
    return atinf(-c0),atinf(-sum(S.residue(v,z,x) for x in pts))
G=lambda Y:(Y+1)/(Y-1)
V1=lambda Y,P:Y/(Y-1)+Y/(P*(P-Y))
V2=lambda Y,P:1/(Y-1)+P**2/(P-Y)
# Cubic calibrates absolute sign: moving X0 between the two mixed states flips the signed coefficient.
c1=atinf(cfun(E(0,0)+Wg(1)+W(Z),[0,1],-R(1,4)))
c2=atinf(cfun(E(0,0)+W(1)+Wg(Z),[0,1],-R(1,4)))
assert c1==-c2 and abs(c1)==R(1,4),(c1,c2)
print('Cubic signs',c1,c2,flush=True)
# Pair of local sections constrained by identical endpoints; exact rational correlator samples.
for Y,P in [(S.Integer(7),S.Integer(3)),(S.Integer(11),R(7,2))]:
    b=[f('b',z)]
    left,right=E(0,0),E(Z,2)
    ar=cfun(b+left+Wg(1)+Wg(Y)+right,[0,1,2,3],R(1,16))
    ar=legs(ar,[0,1,Y])
    sign=S.simplify(ar[0]/(G(Y)/16))
    assert sign**2==1 and ar[0]==ar[1],ar
    strip=sum(cfun(b+left+W(1)+xf+Wg(Y)+right,[0,1,2,3]+df,k*(-R(1,4))) for k,xf,df in PCO(P))
    strip=legs(strip,[0,1,P,Y])
    expect=(sign*(G(Y)-2*V2(Y,P))/16,sign*(G(Y)-2*V1(Y,P))/16)
    assert all(S.simplify(i-j)==0 for i,j in zip(strip,expect)),(strip,expect)
    # Exchange neutral legs and mixed picture roles with p' = y/p.
    # Include the orientation reversal in local coordinate and the reversed
    # boundary-changing spin pairing; the normalized R tensor is unchanged.
    alt=sum(cfun(b+left+Wg(1)+xf+W(Y)+right,[0,1,2,3]+df,k*(-R(1,4))) for k,xf,df in PCO(Y/P))
    alt=legs(alt,[0,1,Y/P,Y])
    assert all(S.simplify(i-j)==0 for i,j in zip(alt,strip[::-1])),(alt,strip)
    print('Independent determinants at',Y,P,'raised',ar,'strip',strip,flush=True)
# Physical odd-field BRST companion computed with one vertical xi difference; no selected-loop assumption.
# xi(0) zero mode u arbitrary; vertical subtraction means evaluate distinct p values.
for Y,P in [(S.Integer(7),S.Integer(3))]:
    def transport(aa,bb,P):
        return cfun(aa+[f('x',P)]+W(1)+Wg(Y)+bb,[i for i in range(4) if any(S.sympify(v[2]).has(eps[i]) for v in aa+bb)],-R(1,4))
    # use the finite p->1 limit rather than coinciding ghost operators at insertion
    Vt=S.Symbol('P')
    wa=atinf(transport(A(0),Yf:=[f('c',Z),f('P',Z,-2),f('x',Z+eps[2])],P)-S.limit(transport(A(0),Yf,Vt),Vt,1))
    wb=atinf(transport([f('c',0),f('P',0,-2),f('x',eps[0])],A(Z),P)-S.limit(transport([f('c',0),f('P',0,-2),f('x',eps[0])],A(Z),Vt),Vt,1))
    assert abs(wa/V1(Y,P))==R(1,4) and abs(wb/V2(Y,P))==R(1,4),(wa,wb)
    print('Off-shell companion pair',wa,wb,flush=True)
# Derive exact plumbing f3-f3' for same f_i as SWY B.1.
Zm=(1-s)/2; Zp=(1+s)/2; Mob=lambda x:(Zm-1)*x/(Zm-x)
yp=S.factor(Mob(Zp)); assert S.simplify(yp-(s+1)**2/(4*s))==0
w=S.Symbol('w'); f1=2*w/(2*alpha+w); f2=(2*alpha+w)/(2*alpha-w)
pl=lambda x:R(1,2)+s/(2*(1-2*x))
ra=S.factor(S.diff(Mob(f1),w).subs(w,0))
rb=S.factor(S.diff(S.cancel(1/Mob(pl(f2))),w).subs(w,0))
assert S.simplify(ra-(s+1)/(alpha*(s-1)))==0
assert S.simplify(rb+4*s/(alpha*(s**2-1)))==0
assert S.simplify(ra+yp*rb)==0
# a=-log ra; right measured in reciprocal coordinate: a'=-log |rb|-tau.
tau=S.log(yp); a=S.log(alpha*(s-1)/(s+1))
D=lambda x:S.factor(s*S.diff(x,s))
ld=D(tau); ad=D(a); sd=ld+2*ad
# Internal local map: w3(p) has zero b and pole c.
bb=(s+1)/2; cc=(s+1)/(2*s)
zp=p*Zm/(p+Zm-1)
w3=S.factor(2*alpha/(1-2*zp))
assert S.simplify(w3-2*alpha/s*(p-bb)/(p-cc))==0
K=1/(p-bb)-1/(p-cc)
# exact X0 contour, exterior orientation: excluded points 0, c.
av1=S.factor(V1(yp,cc)+K.subs(p,0)); av2=S.factor(V2(yp,cc))
assert av1== (s**3-3*s**2+11*s-1)/((s-1)**2*(s+1))
assert av2==(3*s**2+1)/(s*(s-1)**2)
F=S.factor(G(yp)*sd-2*av1*(ld+ad)-2*av2*ad)
assert S.simplify(F+(s**4-14*s**3-18*s-1)/(s**2-1)**2)==0
assert S.limit(F,s,S.oo)==-1
P=16*s/(s*s-1)+2*S.log(1-1/s)
assert S.simplify(-s*S.diff(P,s)-(F+1))==0
# Different concentric PCO contour, not the actual SWY X0.
Fc=S.factor(sd/yp-(1-1/yp)*ld)
Pc=4*s/(s+1)**2+4*S.log(s+1)-2*S.log(s*(s-1))
assert S.simplify(-s*S.diff(Pc,s)-(Fc+1))==0
# Auxiliary mixing and w field rescaling are distinct; the latter changes
# the raw h^2R for nonzero leading mass. Normalize the w coordinate.
h,Rr,C,A0,B0,m1,m2,J,J1,v,beta,gamma=S.symbols('h R C A B m1 m2 J J1 v beta gamma')
xi=S.Symbol('xi')
U=lambda x:-C*x*x/4+C*A0*h*x/2
M=lambda x:m1*h+m2*h*h+J*x+J1*h*x+v*x*x
raw=lambda x:S.expand(M(x)).coeff(h,2)
stat=A0*h+B0*h*h
aux=S.expand(U(xi*(1+gamma*Rr/C))+Rr*M(xi*(1+gamma*Rr/C))).coeff(Rr)
assert S.expand(aux.subs(xi,stat)).coeff(h,2)==raw(stat)
res=S.expand(M(stat)*(1+beta*stat)**2).coeff(h,2)
assert S.expand(res-raw(stat)-2*beta*A0*(m1+J*A0))==0

# Independent complex contour integration and positive heavy tail at two stub choices.
mp.mp.dps=35
for aa in [mp.mpf('2.5'),mp.mpf(7)]:
    for q in [mp.mpf(1),mp.mpf('.37')]:
        ss=4*aa*aa/q; yy=(ss+1)**2/(4*ss); B=(ss+1)/2; C=(ss+1)/(2*ss)
        def pp(th):
            W=mp.sqrt(q)*mp.exp(1j*th)
            k=ss*W/(2*aa)
            return (k*C-B)/(k-1)
        vals=[]
        for fn in [V1,V2]:
            val=mp.fsum(complex(fn(yy,pp(2*mp.pi*k/128))) for k in range(128))/128
            # Evaluate exact rational function independently
            want=mp.mpf(str((av1 if fn==V1 else av2).subs(s,str(ss)).evalf(32)))
            assert abs(val-want)<mp.mpf('1e-9'),(aa,q,val,want)
            vals.append(val)
        print('actual contour',aa,q,vals,flush=True)
    ss=4*aa*aa
    num=mp.quad(lambda x:(2*(7*x**3-x*x+9*x+1)/(x*x-1)**2)/x,[ss,mp.inf])
    exact=16*ss/(ss*ss-1)+2*mp.log1p(-1/ss)
    assert abs(num-exact)<mp.mpf('1e-25')
    comp=4*ss/(ss+1)**2+4*mp.log(ss+1)-2*mp.log(ss*(ss-1))
    print('heavy tail, action coefficient normalized 16v',aa,exact,'concentric',comp,'difference',exact-comp,flush=True)
print('All checks passed.')
