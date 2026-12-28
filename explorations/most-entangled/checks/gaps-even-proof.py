"""Even parity, every l at once (lam=l(l+1) a symbol).  Certifies, with explicit currents, the identity
  2 int_{D+} r^2<h^2> - (1/2) int_S r^2<h^2> + int_cone c(r) dr  =  right-hand side in gaps.md          (all / <Y^2>)
psi = r^3 h_rr/Y obeys psi_tt = psi'' - lam psi/r^2;  U = first-order displacement of the light cone, U' = -psi/(2 r^3).
p_i = d_r^i psi and v_i = d_r^i psi_t.
Step 1 finds J with r^2<h^2> = d_t J^t + d_r J^r.  Step 2 writes 2(J^t+J^r)+c on the cone as a sum of fluxes of the
conserved current of psi_t that is tangent to the cone plus a total derivative dB/dr.  Step 3 compares what is left on the slice."""
import sympy as sp, itertools
r,L=sp.symbols('r lam'); mu=L-2
N=6
p=sp.symbols('p0:%d'%N)      # psi, psi', ... at fixed t
v=sp.symbols('v0:%d'%N)      # psi_t and its r-derivatives
def dr(f): return sp.diff(f,r)+sum(sp.diff(f,p[i])*p[i+1]+sp.diff(f,v[i])*v[i+1] for i in range(N-1))
acc=[p[2]-L*p[0]/r**2]
def Dr(f,n):
    for _ in range(n): f=dr(f)
    return f
def dt(f): return sum(sp.diff(f,p[i])*v[i]+(sp.diff(f,v[i])*Dr(acc[0],i) if sp.diff(f,v[i])!=0 else 0) for i in range(N-2))
dens=sp.Rational(3,2)*p[0]**2/r**4+2*p[1]**2/(L*r**2)+2*(r**2*p[2]+r*p[1]-L*p[0]/2)**2/(L*mu*r**4)
# step 1
Jt=[r**(i+j+1-3)*p[i]*v[j] for i in range(3) for j in range(2)]
Jr=[r**(i+j-3)*p[i]*p[j] for i in range(3) for j in range(i,3)]+[r**(i+j-1)*v[i]*v[j] for i in range(2) for j in range(i,2)]
a=sp.symbols('a0:%d'%len(Jt)); b=sp.symbols('b0:%d'%len(Jr))
JT=sum(x*y for x,y in zip(a,Jt)); JR=sum(x*y for x,y in zip(b,Jr))
def eqs(expr,gens): return sp.Poly(sp.expand(sp.fraction(sp.together(sp.expand(expr)))[0]),*gens,r).coeffs()
s=sp.solve(eqs(dt(JT)+dr(JR)-dens,p+v),a+b,dict=True); assert s
JT,JR=[sp.simplify(x.subs(s[0])) for x in (JT,JR)]; free=sorted((JT.free_symbols|JR.free_symbols)&set(a+b),key=str)
# tangent-to-cone conserved currents: C^t=(1-t)E-r f_t f', cone value r (d f/dr along cone)^2, for f=psi and f=psi_t
# cone variables: q_i = d^i/dr^i of psi along the cone, A=psi'+psi_t, CC=(d_r+d_t)^2 psi, U
q=sp.symbols('q0:5'); A,CC,U=sp.symbols('A CC U')
def dc(f): return (sp.diff(f,r)+sum(sp.diff(f,q[i])*q[i+1] for i in range(4))+sp.diff(f,A)*L*q[0]/r**2
    +sp.diff(f,CC)*(L*A/r**2-2*L*q[0]/r**3)-sp.diff(f,U)*q[0]/(2*r**3))
P1=(A+q[1])/2; V0=(A-q[1])/2; P2=(q[2]+CC)/4+L*q[0]/(2*r**2); V1=(CC-q[2])/4
tocone={p[0]:q[0],p[1]:P1,p[2]:P2,v[0]:V0,v[1]:V1}
cone=-q[0]**2/r**3+2*P1**2/(L*r)+4*L*r*U**2+8*U*P1-4*U*V0
f2=r*(dc(V0))**2      # flux of the tangent current of psi_t; psi's own has the wrong power of r
dim={q[0]:0,q[1]:1,q[2]:2,A:1,CC:2,U:2}   # x ~ psi/r^dim
vs=list(dim); mon=[r**(dim[x]+dim[y]-2)*x*y for i,x in enumerate(vs) for y in vs[i:]]
be=sp.symbols('e0:%d'%len(mon)); w1,w2=sp.symbols('w1 w2')
BB=sum(x*y for x,y in zip(be,mon))
ex=2*(JT+JR).subs(tocone,simultaneous=True)+cone-w2*f2-dc(BB)
s2=sp.solve(eqs(ex,q+(A,CC,U)),list(be)+[w1,w2]+free,dict=True)
assert s2; s2=s2[0]
BB=sp.simplify(BB.subs(s2)); JT=JT.subs(s2); W2=s2.get(w2,w2); 
left=(BB.free_symbols|JT.free_symbols|sp.sympify(W2).free_symbols)-set(q)-{r,L,A,CC,U}-set(p)-set(v)
zero={x:0 for x in left}
BB,JT,W2=[sp.sympify(x).subs(zero) for x in (BB,JT,W2)]
col=lambda e:sp.collect(sp.expand(sp.simplify(e*L*mu)),r)
print('lam*mu*J^t =',col(JT)); print('lam*mu*B =',col(BB)); print('w2 =',sp.factor(W2)); JR=sp.simplify(JR.subs(s2).subs(zero)); print('lam*mu*J^r =',col(JR)); print('check d_t J^t+d_r J^r - r^2<h^2> =',sp.simplify(dt(JT)+dr(JR)-dens))
# step 3: slice. total = int_0^1 [-2J^t + w2 C2^t - dens/2] dr + B(1).   C2^t for f=psi_t : E(f)-r f_t f'
sg=sp.symbols('sigma')
ft=acc[0]; E2=(ft**2+v[1]**2+L*v[0]**2/r**2)/2-r*ft*v[1]
sl=sp.expand(-2*JT+W2*E2-dens/2)
edge=BB.subs({q[0]:p[0],q[1]:p[1]-v[0],q[2]:p[2]-2*v[1]+acc[0],A:p[1]+v[0],CC:p[2]+2*v[1]+acc[0],U:sg},simultaneous=True).subs(r,1)
for name,z,rhs_bulk,rhs_edge in (('metric data',{x:0 for x in v},0,2*L*sg**2+sg*(6*p[0]+2*p[1])+(p[0]+p[1])**2/(2*mu)),
      ('momentum data',{x:0 for x in p},(v[1]**2+L*v[0]**2/r**2)/(L*mu),2*L*sg**2+2*sg*v[0]+v[0]**2/(2*mu))):
    S=sp.expand(sl.subs(z)-rhs_bulk); fs=p[:3] if 'metric' in name else v[:3]
    mm=[r**(i+j-3+e)*fs[i]*fs[j] for i in range(2) for j in range(i,2) for e in (0,2)]+[r**(1+i+e)*fs[i]*fs[2]/r**(2-0) for i in range(2) for e in (0,2)]
    g=sp.symbols('g0:%d'%len(mm)); T=sum(x*y for x,y in zip(g,mm))
    s3=sp.solve(eqs(S-dr(T),p+v),g,dict=True); 
    if not s3: print(name,'NO'); continue
    T=T.subs(s3[0]).subs({x:0 for x in g})
    print('step 3',name,': remainder at the edge =',sp.factor(sp.simplify(sp.expand(T.subs(r,1)+edge.subs(z)-rhs_edge))))
