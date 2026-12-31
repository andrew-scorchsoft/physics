# D352 hostile check: two vanishing slope tests do not control a threshold

31 Dec 2026. Nonphysical exact countermodel and positive sufficient-condition result. Read D351 WARD, SEAM, SOURCE-REF and D349 GRADES, NEUTRAL. Primary inputs were re-read in the available SWY v1 extracted text and MSV v2 source. No claim of an actual additional string contribution.

## 1. What the existing identities determine

SWY 2602.21281v1 (2.8–13) reads the rigid gauge parameter from its action on charged strings connecting the instanton to an auxiliary spectator. This is a **physical calibration** of a Lie generator, not merely a choice of a coordinate on a compact group. On a zero charged background, the classical pure-DD tree response cannot sense a remote D3 through internal mixed open strings: each component of the mixed-edge incidence graph has even degree and therefore contains a cycle. A tree cannot do this. With a spectator CP label, fix the gauge action by its unit physical phase on the probe; the spectator is not a new dynamical integration sector. The SWY (2.16–19) separated NS/R Gaussian ratio is one at every fixed positive h. These inputs fix the completed unmarked body at Euler order zero, as D350. They do not identify the finite projected hard representative.

At finite seam radius D351 exhibits a nonzero marked matrix element with the picture-change difference, even though the pure translation projection and unmarked ground projection kill it. The outer allowed collar bound tends to zero but excludes the threshold-shaped region of the continued expression. The moving-cut derivative (WARD 4) fixes a complement only up to a constant with physical marks held fixed. The raw identity MSV (5.5) fixes a sum over elementary unprojected cells including self-sewing and all parity-weighted partitions; it is not an identity with a prescribed external source projector inserted. The gauge-period contribution has plus sign in the odd Jacobian if theta_phys=A c, since dc=A dtheta_phys. Nothing in periodicity forces A to be independent of retained charged fields or a source-dependent choice of local string gauge coordinate.

Thus a conclusion from conservation of the completed body, disappearance of the unmarked seam or cancellation of moving interfaces is logically weaker than the equality of calibrated derivatives in WARD (5). Moreover even that equality can be true pointwise without controlling the half-order integral. The latter point has a sharp test below.

## 2. A threshold which evades both slope calibrations exactly

Rescale h to absorb kappa. Put t=sqrt(g), h=t H. Consider an additive log-density discrepancy

    f(g,h) = g h³/(h²+g)² = t F(H),     F(H)=H³/(1+H²)².

This is a **mathematical control, not a candidate string vertex**. It is real, smooth and nonnegative for h>=0 and fixed g>0. It is analytic in g near zero at every fixed h>0 and starts at g/h. Its coefficient of g^0 at each fixed positive h is zero, exactly. Also f(g,0)=0, and the actual right Taylor derivative at coincidence, at every fixed g>0, is zero, exactly. Thus adding it to the hard/completed log ratio passes both the separated Euler-zero calibration and the coincident h-slope calibration WARD (5), interpreted literally at fixed g. It can be independent of plumbing cut, so a moving-wall derivative tests nothing about it. Its derivative at h=tH is

    ∂h f = H²(3−H²)/(1+H²)³,

which does not converge jointly to zero. This is the simple mechanism by which a dotted Ward defect can escape both endpoint slope tests. The disconnected disk product and leading order need not change. One can book the toy as a multiplicative density factor exp(f) or as an untransported gauge/source calibration factor of the same logarithm. No physical generator with that discrepancy has been constructed; assigning it to the physical gauge period by fiat would not be legitimate.

The important point is that the exact real leading moment of D351 detects this control. Let r have density 2 r^(2n+2) exp(−r²)/Gamma(n+3/2), and Z=rH have independent Gamma(shape 3, rate 1) density. Let m_n=Gamma(n+2)/Gamma(n+3/2), as in D351. The first-order normalised discrepancy is y_n=E[F(H)]/m_n. Since F(H)=H^(-1) [H²/(1+H²)]², reweighting the Z law by 1/Z and the r law by r gives

    y_n = (1/2) E_{U~Gamma(n+2), Z~Gamma(2)} [(Z²/(U+Z²))²],

where U=r². For fixed Z>0 the square has the exact Laplace integral Z⁴ ∫_0^∞ ds s exp[−s(U+Z²)]. The normalized curvature is therefore

    y2−2y1+y0
      = (1/2) E_{Z~Gamma(2)} ∫_0^∞ ds Z⁴ s exp(−sZ²)
                     (1+s)^(-2) [1/(1+s)−1]²
      > 0 .

Strict positivity follows from the positive integrand for s,Z>0. The integral is finite since the original square is bounded by one. No fit or numerical extrapolation establishes the sign. Independent quadrature gives y0=0.210698630445, y1=0.166325562735, y2=0.137360328138; curvature 0.015407833113. A constant may be added to the integrated finite discrepancy without affecting the moving-interface derivative; the physical protected zeros must be imposed in the same full hard model and cannot be inferred from this toy. This countermodel is to the implication “matching h slopes pointwise and matching all cut variations suffices for the half-order moment”, not a physical violation of supersymmetry or the two protected amplitudes.

A **bare** g/h correction is not itself the dangerous result: at h=tH it gives t/H, and E[1/H|r]=r/2, so y_n=1/2 for all n, hence zero curvature. Similarly, the ordinary regular charged invariant YbarY is t r and is a common normalised response. A fixed-h correction of apparent g/h can arise simply from Gaussian averaging YbarY over light NS modes. Such an apparent pole is not automatically nonuniform physics. The threshold control here differs by a factor (H²/(1+H²))² which changes its radial and scalar response and cannot be represented as the linear term of a uniformly smooth retained cap.

## 3. A useful sufficient local condition and sharper target

For a regular source-independent scalar cap in the retained variables, rotational invariance and CP charge imply the local body expansion

    log J_hard/J_completed = a(g) + A (YbarY) + B h + R(g,Y,h),

with YbarY=t r, h=tH in these units. Assume a(g)=O(g) after the common fixed physical normalization, and |R| <= C[(YbarY+h)²+g] with C independent of g on a fixed local chart. More generally require convergence of this expansion in the weighted three moments; this is the condition the actual physical pushforward must provide. The slope equality on the zero charged slice sets B=0. Then the first-order normalized local moment of the cap is simply A, independent of n. It contributes neither the curvature nor the stationary row. The estimates for the remainder are immediate here: E[r²] finite, E[H²|r]=12/r², E[r^-2] finite for n=0,1,2, so its expectation is O(t²) over the local patch. Any truncated integration or far-region mismatch must be bounded separately; D349 GRADES gives the relevant general collar estimates for regular monomials but does not prove these uniform Taylor assumptions for physical marked transport.

The same argument applies to the body part of a regular gauge-period factor, after its physical spectator calibration. At Y=0 an unsuppressed tree h term would violate the pure-DD tree graph restriction. The first charged tree correction is proportional to YbarY, even if computed at positive h by averaging to something proportional to g/h. A truly independent h-dependent hard body requires either a residual one-loop marked/sewn mismatch, an off-shell compensator not identified with the calibrated frame, or a threshold/nonuniform contribution not reducible to regular retained caps. This narrows the gap; it does not prove those alternatives absent.

Consequently WARD (5) needs strengthening to a uniform statement in the simultaneous h=tH, YbarY=t r limit, with odd/source derivatives taken before restriction. One sufficient route is to prove the above remainder plus the exterior bound for the calibrated body and separately control marked terms. Alternatively directly evaluate the weighted difference of the actual retained-light pushforward before expanding in g at fixed h. The D351 marked seam demonstrates why a projection at finite radius alone cannot supply this bound. The counterexample shows why a formally exact coincidence derivative alone cannot supply it either.

Reproduce check_d352_hostile.py. Its symbolic derivative and limit checks are exact; integration checks illustrate the analytic positive result. It does not calculate an SFT vertex or prove the physical coefficient.

### Optional stronger algebraic control: include the protected zeros

The two protected scalar conditions alone do not rescue this logical implication. In the formal moment model, add an allowed *shape* of affine source increment 8b_d−(6+n)c with c=y1−y0 and b_d=(−y0+6c)/8. Then the resulting y'_n=y_n−y0−n(y1−y0) passes y'_0=y'_1=0 by construction and leaves y'_2=Δ²y>0. This is a countermodel to inference from the two scalar constraints plus the pointwise body tests as equations on arbitrary profiles; it is not an independently established physical source correction. The actual measured b_d,c cannot be assigned this way unless obtained from the physical amplitudes.
