"""Transgression two-form of the complete disk  <Lambda; D, Y, W, mu>  (one closed, four open).

Bare phi charge of V=cJ, Yb, D, Y, W, mu is -6.  A single xi-difference therefore needs both remaining
PCOs in their +2 branch, and two xi-differences vanish identically.  Hence, for PCOs at p=(p1,p2,p3),
   Omega(p) = Omega(ref) +- d beta(p),   beta a base two-form independent of the order of the moves.
Everything is one fixed literal ordering; overall phase stripped.  High-precision mpmath."""
import mpmath as m, itertools
m.mp.dps=150
OFF=m.mpf(10)**-20        # point splitting for regular coincidence limits X.Y->1/4, X.W
def det(M): return m.det(m.matrix(M))
def kernel(P,vel,xi_to,xi_from,a,p):
    """coefficient of Xi=xi(xi_to)-xi(xi_from), X2(a) X2(p).
    P: dict Z(J), B(Y_d of closed), X(O), D, Y, R(mu).  vel: two dicts of velocities, plus 'L'=dlog a_D."""
    cols=[('Z',0),('B',0),('X',0),('D',0),('D',1),('Y',0),('R',0)]
    def val(a,A,p,Q):
        rows=[]
        for v in vel: rows.append([v.get('L',0) if d else v.get(k,0) for k,d in cols])
        for b in (a,p): rows.append([1/(b-P[k])**2 if d else 1/(b-P[k]) for k,d in cols])
        for n in range(3): rows.append([(n*P[k]**(n-1) if n else 0) if d else P[k]**n for k,d in cols])
        C=det(rows)
        E=det([[1/(h-P['B'])**2,1/(h-P['Y'])**2,1/(h-xi_to)-1/(h-xi_from)] for h in (P['D'],A,Q)])
        F=1
        for b in (a,p): F*=(b-P['Z'])*(b-P['X'])**2*(b-P['B'])**4*(b-P['Y'])**4*(b-P['R'])
        return C*E*F/(a-p)**4
    h=m.mpf(10)**-26
    def D1(f): return (8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)
    def G(t,s): return val(a+t,A_(t),p+s,Q_(s))
    A_=lambda t:a+2*t; Q_=lambda s:p+2*s
    dd=D1(lambda t:D1(lambda s:G(t,s)))/16
    z,b,x,y,r=[P[k] for k in 'ZBXYR']
    ext=1/((z-x)*(z-b)*(z-y)*(z-r)*(x-b)**2*(x-y)**2*(x-r)*(b-y)**4*(b-r)*(y-r))
    return dd*ext
def beta(P,vel,p1,p2,p3,order=(0,1,2),refs='BYX'):
    """move p1->refs[0], p2->refs[1], p3->refs[2] in the given order."""
    pos=[p1,p2,p3]; ref=[P[k]+OFF*(1+i) for i,k in enumerate(refs)]; tot=0
    for i in order:
        o=[j for j in range(3) if j!=i]
        tot+=kernel(P,vel,pos[i],ref[i],pos[o[0]],pos[o[1]]); pos[i]=ref[i]
    return tot
if __name__=='__main__':
    c=m.mpc
    P=dict(Z=c('.3','.7'),B=c('.3','-.7'),X=c('1.9','.1'),D=c('-.2'),Y=c('.9','.2'),R=c('-3.1','.4'))
    v=[dict(Z=c('.2','.5'),B=c('-.4'),X=c('1.1'),D=c('.3'),Y=c('-.6','.1'),R=c('.25'),L=c('.7')),
       dict(Z=c('-1.2'),B=c('.9','.3'),X=c('.15'),D=c('-.8'),Y=c('.45'),R=c('.5'),L=c('-.35'))]
    ps=(c('.5','2.1'),c('-1.7','.6'),c('2.8','-1.3'))
    b=[beta(P,v,*ps,order=o) for o in itertools.permutations(range(3))]
    print('order independence',[m.nstr(t,16) for t in b]); assert max(abs(t-b[0]) for t in b)<1e-15*abs(b[0])
    b2=beta(P,v,ps[1],ps[2],ps[0]); assert abs(b2-b[0])<1e-15*abs(b[0]); print('PCO relabelling PASS')
    # SL2 covariance: velocities transform with f', dlog a_D -> + v_D f''/f'(D)
    A=[c('1.3','.2'),c('.4'),c('-.3','.1'),c('1.1')]
    f=lambda z:(A[0]*z+A[1])/(A[2]*z+A[3]); dt=A[0]*A[3]-A[1]*A[2]; df=lambda z:dt/(A[2]*z+A[3])**2
    P2={k:f(t) for k,t in P.items()}
    v2=[{**{k:w[k]*df(P[k]) for k in P},'L':w['L']+w['D']*(-2*A[2]/(A[2]*P['D']+A[3]))} for w in v]
    b3=beta(P2,v2,*[f(t) for t in ps]); print('SL2',m.nstr(b3/b[0],20)); assert abs(b3/b[0]-1)<1e-15
    # exact attached form: with two PCOs on B and Y, the last move is  const * dlog(z/x-1)^dlog(a_D/x) * (x/p3-1), D=0, mu=oo
    Q=dict(Z=P['Z'],B=P['B'],X=c(1),D=c(0),Y=P['Y'],R=m.mpf(10)**30)
    w=[dict(Z=c('.2','.5'),L=c('.7')),dict(Z=c('-1.2'),L=c('-.35'),Y=c('.3'),B=c('.8'))]
    ar=w[0]['Z']*w[1]['L']-w[1]['Z']*w[0]['L']
    k=[beta(Q,w,Q['B']+OFF,Q['Y']+2*OFF,p)/(ar/(Q['Z']-1)*(1/p-1)) for p in ps]
    print('attached constant',[m.nstr(t*Q['R']**0,14) for t in k]); assert abs(k[0]/k[1]-1)<1e-12
