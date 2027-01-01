#!/usr/bin/env python3
"""Mixed Yukawa disk: an actual free-field vertical collar and its nested
four-leg overlaps. No old integrand imported. SWY v1 (2.14), (A.28).
Not a proof of the complete global five-leg SFT chain.
"""
import sympy as s
import mpmath as mp

u,v,q,p,r,t,d,f,y,x,e,b=s.symbols('u v q p r t d f y x e b')
def F(a): return s.factor(s.cancel(s.together(a)))
def dc(a,c): assert F(a-c)==0
def ghostD(B, a=p, c=r, Q=q):
    # η e^(2φ)b branch of X; remove the common -1/4 from SWY A.28.
    # ξ(a)-ξ(c) contraction with η(y), then (2∂y+∂Q).
    I=1/(a-y)-1/(c-y)
    return F((2*s.diff(I,y)*B + I*s.diff(B,Q)).subs(y,Q))

# The common spin/twist overlap with w,λ,μbar is set to one;
# χχ matter pair in the region u,v>1 (or consistently continued)
# from a free 6D complex-fermion bosonisation component.
def G(z): return z*(1-z)/(q*(q-1)*(q-z))
Phi=q**2*(q-1)*(q-u)**2*(q-v)**2/(u*v*(u-v))*1/s.sqrt((u-1)*(v-1))
Matt=(u+v-2)/(2*(u-v)*s.sqrt((u-1)*(v-1)))
Bu=F(G(v)*Phi*Matt)
Bv=-F(G(u)*Phi*Matt)  # opposite ordering of the antighost
dc(Bu,-q*(q-u)**2*(q-v)*(u+v-2)/(2*u*(u-1)*(u-v)**2))
dc(Bv,q*(q-v)**2*(q-u)*(u+v-2)/(2*v*(v-1)*(u-v)**2))
A1,A2=2*ghostD(Bu),2*ghostD(Bv)
# independent check against one PCO on χ (the older BI-LAMBDA strip
# form), for both positions and X0 projected to zero on the remote leg.
for Ai,zi,zj,sg in [(A1,u,v,-1),(A2,v,u,+1)]:
    dc(Ai.subs({p:zi,r:0,q:zj},simultaneous=True),
       sg*zj*(u+v-2)/(zi*(zi-1))*(1/(zi-zj)+1/zj))

# One PCO moved inside χχ collar, q outside. Tangent to a common
# cut v=u+d, with d=εL(u), dv/du=1+d f, f=(log L)'.
A=F(A1+(1+d*f)*A2)
K=F(A.subs({v:u+d,p:u+t*d,r:u},simultaneous=True))
# Independent ξ^1 four-point calculation. Use b_-1 (position) and
# b_0 (scale) on c dc dξ e^-2φ; b_0 c dc=-c.
Phi4=q**2*(q-1)*(q-u)**4/(u**2*(u-1))
I=-1/(u-y)**2
def xiD(B): return F((2*s.diff(I,y)*B+I*s.diff(B,q)).subs(y,q))
H=xiD(s.diff(G(u),u)*Phi4)
Hscale=xiD(-G(u)*Phi4)
dc(H,-(3*q*u-2*q-u**2)/(u*(q-u)*(u-1)))
dc(Hscale,1)
dc(s.limit(K,d,0),2*t*(H+f*Hscale))
# ξ1 auxiliary on same strip has log primitive at fixed q.
dc(H, -1/(u-1)-2/(q-u)-2/u)
print('1  χχ collar = 2t times actual ξ disk position + scale; both old strip limits checked.')

# True cyclic orbit; a reflected orbit is t→1−t as a set.
p0=s.symbols('p0')
orbit=lambda c:[c,1/(1-c),(c-1)/c]
M=lambda j:F(sum(z**j for z in orbit(p0))/3)
dc(M(2),3*M(1)**2-2*M(1)+2)
dc(M(1).subs(p0,1-p0),1-M(1))
P=s.symbols('P')
dc(3*(1-P)**2-2*(1-P)+2,s.Rational(7,4)-(P-s.Rational(1,2))+3*(P-s.Rational(1,2))**2)
# At a finite χχ spacing there IS a quadratic part. This coefficient
# at O(d) is for the strip cut d=εu; it cannot be dropped at a corner.
Q2=F(s.diff(K.subs(f,1/u),d,t,t).subs({d:0,t:0})/2)
dc(Q2,-2*(2*q**2+2*q*u-3*q-u)/(u*(q-u)**2*(u-1)))
assert Q2.subs({u:2,q:3})!=0
print('2  cyclic mean is 1−P; no even quadratic finite collar term, but O(d) coefficient nonzero.')

# Nested corners. Pull back the one-form to the relevant logarithmic
# radial coordinate, with both the physical scale and q rescaled.
# Signs refer to increasing u (for final end use dlog u=−dlog x).
scaled={
 'lambda': F((x*K).subs({u:1+x,d:e*x,f:1/x,q:1+b*x},simultaneous=True)),
 'w': F((x*K).subs({u:x,d:e*x,f:1/x,q:b*x},simultaneous=True)),
 'mu': F((K/x).subs({u:1/x,d:e/x,f:x,q:b/x},simultaneous=True)),
}
# independently build lower vertical four-leg kernels. Local vertices
# at 0, 1, 1+ε, ∞; retained dual Ramond picture −3/2 if R,
# so q represents second PCO on the R plumbing. No b(modulus) left.
z=1+e
GL=(1*z*(1-z))/(b*(b-1)*(b-z))
# w–wbar root, NS in −1 picture. DD fermion pair is 1/(1−z).
Bw=F(GL*b**2*(b-1)**2*(b-z)**2/(z*(1-z))*(1/(1-z)))
# λ root R: local λ at 0 in −1/2, retained R dual at infinity.
# μ root R: retained R dual at 0 in −3/2 and μ at infinity.
spin=(1+z)/(2*(1-z)*s.sqrt(z))
Bl=F(GL*b*(b-1)**2*(b-z)**2/(s.sqrt(z)*(1-z))*spin)
Bm=F(GL*b**3*(b-1)**2*(b-z)**2/(z**s.Rational(3,2)*(1-z))*spin)
dc(Bw,b*(b-1)*(b-z)/(1-z))
dc(Bl,(b-1)*(b-z)*(1+z)/(2*(1-z)))
dc(Bm,b**2*(b-1)*(b-z)*(1+z)/(2*z*(1-z)))
# The actual lower seen by q and both cyclic shifts, all orders ε.
overlaps={k:F(2*ghostD(B, a=1+e*t,c=1,Q=b)) for k,B in [('lambda',Bl),('w',Bw),('mu',Bm)]}
for k in scaled:
    dc(s.limit(scaled[k],x,0),overlaps[k])
    # At e=0 residue is affine in t, but O(e) even pieces may remain.
    assert F(s.diff(s.limit(overlaps[k],e,0),t,t))==0
    assert F(s.diff(overlaps[k],e,t,t).subs({e:0,t:0})) != 0
print('3  exact finite-ε nested w, λ and μ logarithmic residues match independent lower correlators.')
# X0 on the actual retained R leg projects to the constant term at
# infinity (lambda) or zero (mu); the functions vanish there even at
# finite inner collar ratio. An arbitrary off-leg q need not.
dc(s.limit(overlaps['lambda'],b,s.oo),0)
dc(s.limit(overlaps['mu'],b,0),0)
dc(s.limit(overlaps['w'],b,s.oo),-2*t)
dc(s.limit(overlaps['w'],b,0),2*t*(1+e)/(1+e*t))
print('   retained-leg X0 projections: lambda infinity and mu zero vanish; w infinity −2t, w zero finite-cut nonlinear.')

# A quantitative countercheck. Without matching at finite ε the even
# part has a nonzero logarithmic coefficient. After the exact lower
# subtraction, residual on each compact nested chart is regular and
# O(ε); check by separate high precision quadrature.
mp.mp.dps=45
ts=[mp.mpf(2)/5,mp.mpf(5)/3,-mp.mpf(3)/2]
tr=[1-z for z in ts]; t0=[mp.mpf(1)/2,mp.mpf(2),mp.mpf(-1)]
def avg_even(fn): return (sum(fn(z) for z in ts+tr)/6-sum(fn(z) for z in t0)/3)
for key in scaled:
    sf=s.lambdify((x,e,b,t),scaled[key],'mpmath')
    lower=s.lambdify((e,b,t),overlaps[key],'mpmath')
    for bb in [mp.mpf('1.8'),mp.mpf('2.5')]:
        vals=[]
        coeff=[]
        for ee in [mp.mpf('0.008'),mp.mpf('0.004'),mp.mpf('0.002')]:
            L=avg_even(lambda tt:lower(ee,bb,tt))
            assert abs(L)>mp.mpf('1e-5')
            # finite part on one chart; lower subtraction at fixed ee,
            # with domain [0,.12] and unchanged upper and lower cuts.
            E=lambda X:avg_even(lambda tt:sf(X,ee,bb,tt))
            at_small=(E(mp.mpf('1e-12'))-L)/mp.mpf('1e-12')
            assert abs(at_small)<1
            R=mp.quad(lambda X:(E(X)-L)/X,[mp.mpf('1e-12'),mp.mpf('.01'),mp.mpf('.12')])
            vals.append(R); coeff.append(L)
        assert all(abs(vals[j+1]/vals[j])<mp.mpf('.6') for j in range(2))
        assert all(abs(coeff[j+1]/coeff[j])<mp.mpf('.6') for j in range(2))
        print('   chart',key,'beta',str(bb),'eps .008,.004,.002',
              'unmatched log',[float(a) for a in coeff],
              'matched finite remainder',[float(a) for a in vals])
# Yukawa common shift enters S_n with factor 8 (BI-LAMBDA), not a
# proof of the individual absolute y value.
assert 8*(15-21+9)==24
print('4  finite-cut correction is exposed, not silently set to zero; matched compact remainder shrinks linearly.')
print('all checks passed')
