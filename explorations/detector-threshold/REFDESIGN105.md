# Independent check of the duration design constants

D105 · 27 December 2026 · Internal AI calculation with [the comparison code](check_design105.py) in view

I recovered the constants for $a_2=b^2\int s^2H^2\,ds$ from the [scan](SCAN105.md), the [turned covariance](TURN103.md), [two separations](TWO103.md) and the [sampling law](SAMPLING105.md). I used a change of variable on the aperture, orthogonal polynomial elimination and direct propagation of each scalar contrast. This checks the limiting design calculations, conditional on those results. It does not independently establish their inverse estimates.

## Counting the samples

Write $N$ for all independent realisations including references and $C=N/X^2$. The numbers in the following table are the entries of the limiting covariance matrix **multiplied by** $C$. Each simultaneous channel has independent additive noise of standard deviation $\tau$ times the homogeneous ordinary standard deviation at its own pose. The calculations use $\lambda_*=1.259323972$ from the midpoint of the [rate enclosure](SPECTRAL.md).

| Design | $\tau$ | $V_{00}$ | $V_{02}$ | $V_{22}$ | $\sqrt{V_{22}}$ | $C$ for 95% half-width 0.1 on $a_2$ |
|---|---:|---:|---:|---:|---:|---:|
| Five settings and one reference | 0 | 40.712683 | 0 | 14.762161 | 3.84216 | 5,670.82 |
| Six covariances at two separations | 0 | 1,012,685,102 | −23,394,332 | 647,678.83 | 804.785 | 248,803,157 |
| Five settings and one reference | 0.01 | 40.720826 | 0 | 14.765114 | 3.84254 | 5,671.96 |
| Six covariances at two separations | 0.01 | 440,869,685,506 | −10,798,319,234 | 265,013,201 | 16,279.23 | 101,803,729,801 |

The final column uses $z_{.975}^2V_{22}/0.1^2$ with standard normal quantile $z_p$. The corresponding variance ratios are approximately 43,874 and 17,948,606. Both comparisons use the specified designs and allocations. The six-covariance design also estimates several other coefficients. The scan needs access to a larger region and a stable field there. Equal noise ratios across separations can require different physical read noise. These results neither optimise the two designs nor establish a lower bound on the sampling cost. They give no particular finite $X$ at which a stated coverage holds.

## Check by scalar contrasts

For the scan put $R=4$, $u=9/25$, $B=3-u$, $e=1-u/2$ and $\alpha=2\sqrt R\,\lambda_* /(R+1)$. I obtain $\mu=0.00928412674460$ and $t=e(1+4\mu)-6\mu=0.794747175255$. Write $x_0,x_l,x_1,y_0,y_t$ for the five ordinary variance errors in homogeneous units multiplied by $X$, with subscripts denoting squared offsets and $l=1/2$. The two moment errors at leading order are
$$
 \frac{2(2x_l-x_0-x_1)}{\alpha B},\qquad
 \frac{(y_t-y_0)/t-e(x_1-x_0)}{2\alpha Bu}.
$$
The common homogeneous subtraction cancels, and error in the homogeneous divisor has vanishing effect at this order. Each of the six groups has $N/6$ samples. Each individual scaled variance error therefore has limiting variance $12(1+\tau^2)^2/C$. The two displayed weight vectors are exactly orthogonal. Thus
$$
 V_{00}=\frac{288(1+\tau^2)^2}{(\alpha B)^2},
 \qquad V_{02}=0,\qquad
 V_{22}=\frac{6(1+\tau^2)^2}{(\alpha B u)^2}(t^{-2}+e^2).
$$
The tiny nonzero off-diagonal output of floating-point multiplication is roundoff. The sixth group is charged even though its leading coefficient vanishes. A ratio-only study could drop it. Equal allocation across the five remaining independent groups then multiplies these contrast variances by $5/6$ in the ratio calculation, given the common calibration assumptions. The $a_2$ contrast alone also omits $x_l$.

## Check by eliminating the nuisance coefficients in stages

Use $x=4z^2$ on the aperture. Let $P_1,P_2,P_3$ be the monic orthogonal polynomials for the law of $x$. For gain $P$ the response at each separation has the form
$$
 c_R\langle P\rangle + 2w bM\langle P W\rangle
 -\frac{\alpha B}{16} a_0 \langle P x^2\rangle
 +\frac{\alpha}{2}\left(Bu a_2+(2-u)w p_0\right)\langle P x\rangle ,
 \qquad w=1-u.
$$
Here $W$ is [the integration-by-parts factor](TWO103.md), and the geometric coefficients are evaluated at that separation. At the longer separation $P_3$ gives $bM$ alone and $P_2$ then gives $a_0$. At both separations use $P_1$ to remove the unknown constants and recover the two linear combinations of $a_2,p_0$. Divide each by $(2-u)w$ and difference to remove $p_0$.

For each recovered parameter, this specifies an effective polynomial $P$ at each pose. These polynomials have zero aperture mean. They represent **postprocessing** the measured monomials. If $P,Q$ have coefficient vectors $p,q$ in that basis, the scaled covariance contribution per pose is
$$
 8\left[(1+\tau^2)\left(\langle PQ\rangle+\tau^2 p^\top q\right)
             +\tau^4p_0q_0\right].
$$
Here $p_0,q_0$ mean constant coefficients only. The last term comes from sharing the same noisy ordinary channel. The factor eight counts the signal and reference groups at this pose, each of size $N/4$. For $a_2$ the four longer-pose weights are approximately $110.33,-14780.23,199895.65,-538745.71$. The two shorter-pose weights are $11.54,-310.75$. This explains the read-noise penalty in this basis. Implementing a different physical gain would change that calculation.

## Additional decision checks

At $a_0=1$ the two Figure 6 offsets differ in $a_2$ by $1.11^2-0.50^2$. A midpoint decision between **specified** alternatives uses $z_{.95}$, giving $C=165.67$ for the scan at $\tau=0.01$. The midpoint depends on the common shape. The centred peak-one gain gap is $0.00114551554$. I integrated the standard bump and its derivative directly at the two offsets and found an ordinary variance gap of $-0.525503707$, giving $C=313.57$ at the same noise ratio for the scalar comparison with a reference. This is much stronger than applying the shape-independent gap floor $0.021402514$. A floor substituted in the decision equation gives a conservative sufficient multiplier when the hypotheses and midpoint are specified.

For $a_0\ge1$, $0\le a_2/a_0\le2.25$, simultaneously bounding the absolute moment errors by $\delta_j=z_{.9875}\sqrt{V_{jj}/C}$ suffices for limiting coverage at least 95% by a union bound. Requiring $\delta_2+2.35\delta_0\le0.1$ ensures a positive estimated denominator on that event and ratio error at most 0.1. At $\tau=0.01$ this gives $C=178293.46$ for the scan. A Gaussian interval directly on the ratio need not work at fixed $C$.

## Reproduction

This uses mpmath at 55 decimal digits, integrating in $2z=\tanh y$ on the positive half aperture. The edge weight in the new variable decays faster than exponentially. The code also checks $\langle x^k W\rangle=-2k\langle x^k\rangle$ by quadrature. These are numerical cross-checks, without interval certification.

```python
from mpmath import mp as M
M.dps=55
f=M.mpf
lam=f("1.259323972")
def moment(k, extra=False):
    def integrand(t):
        x=M.tanh(t)**2
        a=-M.log(4)-2*M.log(M.cosh(t))
        W=1+16*a*M.sinh(t)**2
        return x**k*M.exp(-4*a*a)/M.cosh(t)**2*(W if extra else 1)
    return M.quad(integrand,[0, .5, 1, 2, 4, 10])
m=[moment(k) for k in range(7)]
mw=[moment(k,True)/m[0] for k in range(4)]
m=[x/m[0] for x in m]
assert max(abs(mw[k]+2*k*m[k]) for k in range(4)) < f("1e-40")
mu=m[1]/4
def geo(R):
    w=4*R/(1+R)**2
    return lam*M.sqrt(w),2+w,1-w,2*w
L=geo(5+2*M.sqrt(6))
S=geo(f(4))
def avg(P,k=0):
    return M.fsum(P[i]*m[k+i] for i in range(len(P)))
def dot(a,b):
    return M.fsum(x*y for x,y in zip(a,b))
def gram(P,Q):
    return M.fsum(Q[i]*avg(P,i) for i in range(len(Q)))
ortho=[]
for i in range(4):
    p=M.eye(4)[:,i]
    for q in ortho:
        p-=q*gram(q,p)/gram(q,q)
    ortho.append(p)
def infer(yL,yS):
    A,B,u,d=L
    P,Q,R=ortho[1:]
    bM=dot(yL,R)/(d*dot(R,mw))
    a0=-16*(dot(yL,Q)-d*dot(Q,mw)*bM)/(A*B*avg(Q,2))
    def slope(y,g):
        a,b,h,k=g
        c=dot(y,P)-k*dot(P,mw)*bM+a*b*avg(P,2)*a0/16
        return 2*c/(a*avg(P,1)*(1-h)*(2-h)), b*h/((1-h)*(2-h))
    cl,al=slope(yL,L)
    cs,a_short=slope(yS,S)
    return a0,(cl-cs)/(al-a_short)
def weights(i):
    return M.matrix([infer(v[:4,:],v[4:,:])[i] for v in [M.eye(6)[:,k] for k in range(6)]])
h,g=weights(0),weights(1)
def cov(P,Q,r):
    def term(p,q):
        assert max(abs(avg(p)),abs(avg(q))) < f("1e-40")
        return (1+r)*(gram(p,q)+r*dot(p,q))+r*r*p[0]*q[0]
    return 8*(term(P[:4,:],Q[:4,:])+term(P[4:,:],Q[4:,:]))
A,B,u,d=S
e=1-u/2
t=e*(1+4*mu)-6*mu
print(M.nstr([mu,t],18))
for tau in [f(0),f(".01")]:
    r=tau*tau
    scale=(1+r)**2/(A*B)**2
    scan=(288*scale,f(0),6*scale*(1/t**2+e*e)/u**2)
    six=(cov(h,h,r),cov(h,g,r),cov(g,g,r))
    for a,b,c in [scan,six]:
        C=200*M.erfinv(f(".95"))**2*c
        print(M.nstr([a,b,c,M.sqrt(c),C],18))
    print("variance penalty", M.nstr(six[2]/scan[2],18))
z95=M.sqrt(2)*M.erfinv(f(".90"))
z9875=M.sqrt(2)*M.erfinv(f(".975"))
h1,h2,delta=f(".5"),f("1.11"),f(".22")
diff=h2**2-h1**2
def shape(x):
    return M.exp(1-1/(1-(x/delta)**2)) if abs(x)<delta else 0
def H(x):
    return M.diff(shape,x)
def integ(g):
    return M.quad(g,[-delta,0,delta])
en=2*integ(lambda x: H(x)**2)
P=2*integ(lambda x: shape(x)**2)/en
msq=integ(shape)**2/en
dx4=2*integ(lambda x: ((x+h2)**4-(x+h1)**4)*H(x)**2)/en
dxpsi=2*integ(lambda x: ((x+h2)**2-(x+h1)**2)*shape(x)**2)/en
gap=A*(-B*u*u*dx4+4*u*(1-u)*((1-3*u/2)*dxpsi-(2-3*u)*2*(h2-h1)*msq)+2*B*u*mu*diff)
varq=m[2]/16-mu**2
gain=2*B*u*A*diff*varq/(f(".25")-mu)
sg=A*f(".3461")*diff/16
print(M.nstr([gap,gain,sg],17))
for tau in [f(0),f(".01")]:
    r=tau*tau
    s0=M.sqrt(288)*(1+r)/(A*B)
    s2=M.sqrt(6*(1/t**2+e*e))*(1+r)/(A*B*u)
    print(M.nstr([32*z95**2*(1+r)**2/gap**2,16*z95**2*(1+r)*(varq/(f(".25")-mu)**2+r)/gain**2,32*z95**2*(1+r)**2/sg**2,(2*z95*s2/diff)**2,(z9875*(s2+f("2.35")*s0)*10)**2],17))
```
