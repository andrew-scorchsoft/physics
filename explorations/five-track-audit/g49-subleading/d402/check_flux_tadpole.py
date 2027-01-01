#!/usr/bin/env python3
"""D402: finite relative magnetic angle, mixed annulus single auxiliary tadpole.

No prior research code imported. mpmath. The open strip length is T, q=e^-T,
periodic cylinder coordinate x; Jacobi argument x/(2i), nome sqrt(q).
One CP orientation, flat coordinate (no external stubs). The local one-form
conventions are those of the SWY A.28 PCO and the pure D390 measure.
"""
import mpmath as m

m.mp.dps = 45
S = (3, 4, 2)
A = {3: m.mpf(0), 4: m.mpf(0), 2: m.mpf('0.5')}
B = {3: 0, 4: 1, 2: 0}
GSO = {3: 1, 4: -1, 2: -1}


def jt(d,x,T):
    return m.jtheta(d, x/(2j), m.exp(-T/2))


def E(x,T):
    q = m.exp(-T/2)
    return 2j*m.jtheta(1,x/(2j),q)/m.jtheta(1,0,q,1)


def char(d,nu,T):
    """Lattice charge trace; independent of the half-period theta shift."""
    a,b = A[d], B[d]
    nmax = int(m.ceil(1 + m.sqrt(2*(m.mp.dps+8)*m.log(10)/T)))
    return sum((-1)**(b*n)*m.exp(-T*(n+a+nu)**2/2)
               for n in range(-nmax,nmax+1))


def prodchar(d,nu,T):
    """Jacobi triple product, using the two shifted oscillator towers."""
    a,b = A[d], B[d]
    q = m.exp(-T)
    sigma = (-1)**b
    t = q**(a+nu)
    return q**((a+nu)**2/2)*m.qp(q,q)*m.qp(-sigma*t*q**m.mpf('.5'),q)*m.qp(-sigma/t*q**m.mpf('.5'),q)


def weights(J,T):
    return {3: jt(3,0,T)**3*jt(2,J*T,T)**2,
            4: -jt(4,0,T)**3*jt(1,J*T,T)**2,
            2: -jt(2,0,T)**3*jt(3,J*T,T)**2}


def weight_direct(J,T):
    return {d: GSO[d]*char(d,0,T)**3*char(d,m.mpf('.5')+J,T)
            *char(d,m.mpf('.5')-J,T)*m.exp(T*J**2) for d in S}


def common(J,h,T):
    """Matter bosonic mixed/DD ratio with common fermionic q^(J^2) absorbed.
    The remaining eta^(-12) and 1/2 open spin projection use D390 units.
    """
    q = m.exp(-T)
    nu = m.mpf('.5')+J
    oscillator = (m.qp(q,q)**4/(m.qp(q**nu,q)**2*m.qp(q**(1-nu),q)**2))
    eta12 = q**m.mpf('.5')*m.qp(q,q)**12
    return m.exp(-h*T)*q**m.mpf('.25')*oscillator/eta12/2


def omega(d,u,T,w=1):
    return -w/4*E(2*u,T)/E(u,T)**2*jt(d,0,T)/jt(d,u,T)**2


def tad(J,h,u,T):
    w = weights(J,T)
    return common(J,h,T)*sum(omega(d,u,T,w[d]) for d in S)


def direct_ghost(d,u,T,x0):
    """Wick calculation with eta position y and b, e^(2phi) position w
    separated until derivatives are applied. One free xi zero-mode insertion
    x0; c derivative contraction excludes flat bc zero modes. Theta factors
    are the superghost reciprocal charge correlator; spin weight is external.
    """
    q = m.exp(-T)
    def C(w):
        # b(w) dc(0), absolutely convergent geometric expansion on 0<Re w<T
        nmax = int(m.ceil((m.mp.dps+10)*m.log(10)/min(m.re(w),T-m.re(w)))) + 3
        return sum(n*(m.exp(-n*w) + m.exp(n*w)*q**n)/(1-q**n)
                   for n in range(1,nmax+1))
    def ghost(x,y,w):
        # ∂xi(x) evaluated below, plus free zero mode at x0
        gh = jt(d,x0+x-2*y+2*w,T)/(jt(d,x-y+2*w,T)*jt(d,x0-y+2*w,T))
        return C(w)*gh*E(x0-x,T)/(E(x0-y,T)*E(x-y,T))*E(w,T)**4
    F = lambda y,w: m.diff(lambda x: ghost(x,y,w),0)
    return -(2*m.diff(lambda y: F(y,u),u)+m.diff(lambda w: F(u,w),u))/4


def collision_fp(d,p,T):
    """Centered χχ wall before taking the short-distance limits.
    The normal fermion charge is unshifted. Its theta ratio is independent
    of the other directions' relative magnetic boundary conditions.
    """
    def f(x):
        j,k=-x/2,x/2
        return (jt(d,p-k,T)*jt(d,k-j,T)
                /(jt(d,p-j,T)*jt(d,0,T)**2)
                *E(j-p,T)/(E(j-k,T)*E(p-k,T)))
    def sym(x):
        return (f(x)+f(-x))/2
    x=m.mpf('1e-7')
    return (4*sym(x)-sym(2*x))/3


def col_analytic(d,p,T):
    return (m.diff(lambda u: E(u,T),p)/E(p,T)
            -m.diff(lambda u: jt(d,u,T),p)/jt(d,p,T))/jt(d,0,T)


def relative(x,y):
    return abs(x-y)/(1+max(abs(x),abs(y)))


def contour(J,h,T,u0,n=80):
    return sum(tad(J,h,u0+2j*m.pi*k/n,T) for k in range(n))/n


def contour_pair(J,h,T,u0,n=40):
    """Independent local wall derivative and ghost formula, averaged on one
    X0 circle. Both use the same actual annulus spectral prefactor."""
    nome=m.exp(-T/2)
    C=common(J,h,T)
    w=weights(J,T)
    t0={d:m.jtheta(d,0,nome) for d in S}
    ep=m.jtheta(1,0,nome,1)
    tad_sum=wall_sum=0
    for k in range(n):
        z=(u0+2j*m.pi*k/n)/(2j)
        t1=m.jtheta(1,z,nome)
        # E(2u)/E(u)^2
        er=m.jtheta(1,2*z,nome)*ep/(2j*t1*t1)
        ded=m.jtheta(1,z,nome,1)/(2j*t1)
        for d in S:
            td=m.jtheta(d,z,nome)
            tad_sum+=-w[d]*er*t0[d]/td**2/4
            # independently expanded subtracted collar coefficient
            wall_sum+=w[d]*(ded-m.jtheta(d,z,nome,1)/(2j*td))/t0[d]
    # wall normalisation: two χχ collision orientations, ΔW/a = -C_FP/2
    return C*tad_sum/n,-C*wall_sum/(2*n)


def integrate_sections():
    """Sections agree on long circle asymptotics but differ on finite cell.
    f(T) is difference of weights for two reflected PCO contours. Below
    each transition it is zero (symmetric), above it is +1, retained cubic.
    The vertical motion alone has zero phi-charge in a one-auxiliary annulus.
    """
    import numpy as np
    m.mp.dps=26
    a=m.mpf('1.37')
    J,h=m.mpf('.11'),m.mpf('.16')
    def light(T):
        return -(m.exp(-T*(h+J))+m.exp(-T*(h-J)))/4
    def f(T,start,stop):
        x=(T-start)/(stop-start)
        if x<=0: return m.mpf(0)
        if x>=1: return m.mpf(1)
        return x*x*(3-2*x)
    def run(start,stop,u0,cut,ng):
        # Draw f smoothly between reflected contours; both avoid spurious
        # poles (Re u0 < T/2) over the support.
        xg,wg=np.polynomial.legendre.leggauss(ng)
        cuts=[m.mpf(start),m.mpf(stop),m.mpf(9),m.mpf(16),m.mpf(cut)]
        out=[m.mpc(0),m.mpc(0)]
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            for x,weight in zip(xg,wg):
                T=(lo+hi)/2+(hi-lo)/2*float(x)
                p=f(T,start,stop)*(hi-lo)/2*float(weight)
                s,w=contour_pair(J,h,T,m.mpf(u0),n=32)
                out[0]+=p*(s-light(T))
                out[1]+=p*(w-light(T))
        assert abs(out[0]-out[1])<m.mpf('2e-20')
        print('section',start,stop,'u0=',u0,'cut',cut,
              'hard a*T=',m.nstr(a*out[0],14),
              'matched a*Wall=',m.nstr(a*out[1],14))
        return out[0],out[1]
    svals=[]
    for section in [(3,4,'.8'),(4,6,'1.1')]:
        r1=run(*section,26,10)
        r2=run(*section,42,12)
        # Not identical separately: omitted heavy tail at finite cutoff.
        # But each paired hard remainder converges, and their difference
        # stays below 1e-20 at either cutoff/section.
        assert abs(r1[0]-r2[0])<m.mpf('2e-4')
        svals.append(r2[0])
    assert abs(svals[0]-svals[1])>m.mpf('.001')
    m.mp.dps=45


def main():
    # Save target criteria in report; matrix of nonzero flux, h>|J| and T.
    # Compare charge lattice, Jacobi product and half-period-translated form.
    for T,J in [(m.mpf('2'),m.mpf('.12')),
                (m.mpf('4.3'),m.mpf('-.21')),
                (m.mpf('9'),m.mpf('.31'))]:
        w = weights(J,T)
        ref = weight_direct(J,T)
        for d in S:
            for nu in (0,m.mpf('.5')+J,m.mpf('.5')-J):
                assert relative(char(d,nu,T),prodchar(d,nu,T))<m.mpf('1e-37')
            assert relative(w[d],ref[d])<m.mpf('1e-36')
        assert abs(w[4])>m.mpf('1e-8') # former ND zero is activated
        # Independent D311 exact body character, in our strip coordinate.
        q=m.exp(-T); eta6=q**m.mpf('.25')*m.qp(q,q)**6
        body=common(J,0,T)*sum(w[d]/jt(d,0,T) for d in S)
        quotient=-jt(1,-T/2,T)**2*jt(1,-J*T,T)**2/(eta6*jt(1,-T/2-J*T,T)*jt(1,-T/2+J*T,T))
        assert relative(body,quotient)<m.mpf('1e-39')
        print('T,J=',T,J,'weighted theta4=',m.nstr(w[4],10))
    # Zero-field limit reproduces D390; finite flux even under simultaneous
    # reversal, all three weighted ghost kernels tested individually.
    T = m.mpf('3.5')
    w = weights(0,T)
    assert abs(w[4])<m.mpf('1e-80') and relative(w[3],jt(3,0,T)**3*jt(2,0,T)**2)<m.mpf('1e-40')
    assert relative(w[2],-jt(2,0,T)**3*jt(3,0,T)**2)<m.mpf('1e-40')
    for T,J,h,u in [(m.mpf('2.7'),m.mpf('.09'),m.mpf('.13'),m.mpf('.42')),
                    (m.mpf('5'),m.mpf('.17'),m.mpf('.2'),m.mpf('1.1')),
                    (m.mpf('8'),m.mpf('-.22'),m.mpf('.31'),m.mpf('1.4'))]:
        w = weights(J,T)
        x0 = m.mpc('.18','.47')
        total_direct=0
        maxres=0
        for d in S:
            od=omega(d,u,T)
            dg=direct_ghost(d,u,T,x0)
            dg0=direct_ghost(d,u,T,m.mpf(0))
            assert relative(dg,dg0)<m.mpf('1e-32')
            assert relative(od,dg)<m.mpf('1e-32'), (T,J,u,d,od,dg)
            assert relative(omega(d,-u,T),-od)<m.mpf('1e-39')
            fp=collision_fp(d,u,T)
            ca=col_analytic(d,u,T)
            assert relative(fp,ca)<m.mpf('2e-25')
            assert relative(ca,-2*od)<m.mpf('1e-39')
            total_direct+=w[d]*dg
            maxres=max(maxres,relative(od,dg),relative(fp,-2*od))
        tt=tad(J,h,u,T)
        assert relative(tt,common(J,h,T)*total_direct)<m.mpf('1e-32')
        assert relative(tad(-J,h,u,T),tt)<m.mpf('1e-39')
        assert relative(tad(J,h,-u,T),-tt)<m.mpf('1e-39')
        assert abs(tt)>m.mpf('1e-4') # separated auxiliary insertion not zero
        wall=common(J,h,T)*sum(w[d]*collision_fp(d,u,T) for d in S)
        a=m.mpf('1.37') # a=4(P−Q) arbitrary
        assert relative(-a/2*wall,a*tt)<m.mpf('1e-23')
        print('T,J,h,u=',T,J,h,u,'separated tadpole=',m.nstr(tt,12),
              'max Wick/collision check=',m.nstr(maxres,5))
    # On long strips the circle average gives −1/4 per split W eigenstate;
    # the R block has zero constant. The bosonic and normal-cluster factors
    # are already included. Verify against independently fixed SWY cubic,
    # at nonzero angle and zero angle. Whole retained pole, no J expansion.
    for J,h in [(m.mpf('0'),m.mpf('.04')),
                (m.mpf('.11'),m.mpf('.16')),
                (m.mpf('-.07'),m.mpf('.09'))]:
        for T in map(m.mpf,('25','40','60')):
            u0=m.mpf('1.2')
            val=contour(J,h,T,u0)
            light=-(m.exp(-T*(h+J))+m.exp(-T*(h-J)))/4
            assert abs(val/light-1) < 20*m.exp(-(m.mpf('.5')-2*abs(J))*T)
            if T==60: assert abs(val/light-1)<m.mpf('1e-7')
            print('J,h,T=',J,h,T,'contour / retained light =',
                  m.nstr(val/light,12))
    # Fixed-t cells have exact evenness in J. At zero nonzero finite flux
    # quadratic variation is not forbidden in the separated ghost term.
    T,h,u=m.mpf(4),m.mpf('.2'),m.mpf('.8')
    z=m.mpf('1e-5')
    second=(tad(z,h,u,T)+tad(-z,h,u,T)-2*tad(0,h,u,T))/z**2
    assert abs(second)>m.mpf('.01')
    print('separated tadpole nonzero flux curvature at J=0:',m.nstr(second,12))
    # When the outer PCO reaches xi^1, the finite-angle vacuum is no longer
    # zero. The residue is calibrated independently by the D311 quotient.
    T,h,J,u=m.mpf(4),m.mpf('.2'),m.mpf('.13'),m.mpf('1e-6')
    q=m.exp(-T); eta6=q**m.mpf('.25')*m.qp(q,q)**6
    Z=-jt(1,-T/2,T)**2*jt(1,-J*T,T)**2/(eta6*jt(1,-T/2-J*T,T)*jt(1,-T/2+J*T,T))
    res=-m.exp(-h*T)*Z/2
    assert abs(u*tad(J,h,u,T)-res)<m.mpf('1e-11')
    assert abs(u*tad(0,h,u,T))<m.mpf('1e-11')
    assert abs(res)>m.mpf('.01')
    print('finite angle PCO-at-xi residue from separate body character:',m.nstr(res,12))
    integrate_sections()
    print('all finite-flux mixed auxiliary tadpole checks passed')

if __name__=='__main__':
    main()
