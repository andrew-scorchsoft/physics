"""Exact four-point leading DBI + Einstein-scalar exchange tensor benchmark.
All-incoming complex null momenta. Overall g_phi kappa and i stripped.
"""
import sympy as S
I=S.I
R=S.Rational
g=S.diag(-1,1,1,1)
def vec(l,d):
    m=S.Matrix(l)*S.Matrix(d).T
    return S.Matrix([(m[0,0]+m[1,1])/2,(m[0,1]+m[1,0])/2,
                     (m[1,0]-m[0,1])/(2*I),(m[0,0]-m[1,1])/2])
def dot(v,w):return S.simplify((v.T*g*w)[0])
def br(v,w):return S.det(S.Matrix.hstack(S.Matrix(v),S.Matrix(w)))
def biv(k,e):return k*e.T-e*k.T
def ff(f,h):return S.trace(f.T*g*h*g).simplify()
def trace(h):return S.trace(g*h)
def hp(h,v,w):return S.simplify((v.T*g*h*g*w)[0])
def vmax(f1,f2,h):
    # Euclidean action metric variation of 1/4 F², F=i f.
    return S.simplify(S.trace(g*h*g*(f1*g*f2.T+f2*g*f1.T))/2-trace(h)*ff(f1,f2)/4)
def vph(f1,f2):return ff(f1,f2)/2
def vss(h,p,q,fulltrace=None):
    return S.simplify(hp(h,p,q)-(trace(h) if fulltrace is None else fulltrace)*dot(p,q)/2)
def calc(k,e,h,fulltrace=None):
    f=[biv(k[j],e[j]) for j in range(2)]
    # Contact from multiplying the D3 Maxwell metric coupling by the dilaton.
    contact=-vmax(f[0],f[1],h)
    unit=[S.eye(4)[:,j] for j in range(4)]
    exchange=[]
    for i,j in ((0,1),(1,0)):
        q=-k[i]-k[3]
        a=S.Matrix([vph(f[i],biv(q,u)) for u in unit])
        b=S.Matrix([vmax(f[j],biv(-q,u),h) for u in unit])
        exchange.append(S.simplify(-(a.T*g*b)[0]/dot(q,q)))
    q=-k[3]-k[2]
    bulk=S.simplify(-vss(h,k[3],q,fulltrace)*vph(f[0],f[1])/dot(q,q))
    return list(map(S.simplify,[contact,*exchange,bulk,sum(exchange)+contact+bulk]))
# generic four point fixtures; solve last two square spinors from momentum conservation
def fixture(L,D):
    a,b=L[2],L[3]
    A=S.Matrix.hstack(S.Matrix(a),S.Matrix(b))
    DD=A.inv()*(-sum((S.Matrix(l)*S.Matrix(d).T for l,d in zip(L[:2],D)),S.zeros(2)))
    D=D+[tuple(DD.row(0)),tuple(DD.row(1))]
    k=[vec(l,d) for l,d in zip(L,D)]
    assert sum(k,S.zeros(4,1))==S.zeros(4,1)
    assert all(dot(v,v)==0 for v in k)
    return L,D,k
for L,D,k in [fixture([(1,0),(0,1),(2,3),(4,5)],[(-14,-20),(-18,-26)]),
              fixture([(2,1),(1,-1),(3,1),(1,4)],[(2,-3),(1,5)])]:
    rg=(1,-2); rd=(2,3)
    e=[vec(L[j],rd)/br(D[j],rd) for j in range(2)]
    # positive helicity graviton, reference chosen independently
    e3=vec(rg,D[2])/br(rg,L[2])
    h=e3*e3.T
    assert all(dot(k[j],e[j])==0 for j in range(2))
    assert dot(k[2],e3)==0
    vals=calc(k,e,h)
    print('h+ contact, open1, open2, scalar exchange, sum:',vals)
    # changing graviton gauge reference; also verify longitudinal Ward
    h2=vec((3,2),D[2])/br((3,2),L[2])
    h2=h2*h2.T
    assert S.simplify(calc(k,e,h2)[-1]-vals[-1])==0
    for ref in [S.Matrix([1,2,3,4]),S.Matrix([0,1,I,2])]:
        hg=k[2]*ref.T+ref*k[2].T
        assert calc(k,e,hg)[-1]==0
    # gauge-equivalent breathing scalar tangent metric aη, full ten-trace 2a:
    assert calc(k,e,g,2)==[0,0,0,0,0]
    # physical projected transverse tangent trace graviton; full trace zero:
    r=k[3]
    hS=g-(k[2]*r.T+r*k[2].T)/dot(k[2],r)
    assert trace(hS)==2
    assert calc(k,e,hS,0)[-1]==0
    # compare a helicity amplitude basis for graviton 3, scalar 4.
    # Little groups: photons +2, graviton −4, mass dimension two.
    # M proportional to <12>² [34]² <14>² <24>²/(<...>...), see text.
    print('vphi(1,2)',vph(biv(k[0],e[0]),biv(k[1],e[1])))
    # Candidate residue-determined gravitational factor from 4pt gauge invariants:
    # <12>^4 [13]^2 [23]^2 /(s12 s13 s23) has photon weights +2 each,
    # graviton -4 and dimension 2.
    s12=-2*dot(k[0],k[1]);s13=-2*dot(k[0],k[2]);s23=-2*dot(k[1],k[2])
    shape=br(L[0],L[1])**4*br(D[0],D[2])**2*br(D[1],D[2])**2/(s12*s13*s23)
    assert S.simplify(vals[-1]/shape)==S.Rational(1,16)
    print('shape, amplitude / shape',shape,S.simplify(vals[-1]/shape))
    # Independent reference gauge removes the scalar pole contribution at
    # generic kinematics; its effect reappears in the changed open residues.
    es=[vec(L[j],D[2])/br(D[j],D[2]) for j in range(2)]
    eh=vec(L[3],D[2])/br(L[3],L[2])
    hv=calc(k,es,eh*eh.T)
    assert hv[0]==hv[3]==0
    assert S.simplify(hv[-1]-vals[-1])==0
    prod=dot(eh,k[0])*dot(eh,k[1])*dot(es[0],k[3])*dot(es[1],k[3])
    for i,j,si in ((0,1,s23),(1,0,s13)):
        assert S.simplify(hv[i+1]+prod/si)==0
    B=vph(biv(k[0],es[0]),biv(k[1],es[1]))
    assert S.simplify(B-br(L[0],L[1])**2/4)==0
    wein=-B*(dot(eh,k[0])**2/s13+dot(eh,k[1])**2/s23)
    assert S.simplify(wein-hv[-1])==0
    for j in range(2):
        e2=e.copy();e2[j]=e2[j]+(1+I)*k[j]
        assert S.simplify(calc(k,e2,h)[-1]-vals[-1])==0
print('Exact tensor channels, gauge/reference invariance, two scalar polarizations and soft-graviton identity all pass.')
