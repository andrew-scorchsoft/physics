"""Integrate the six trace-chi directions analytically by degree-4 cubature.
Test against independent 3^6 tensor Gauss-Hermite and pointwise action.
Requires repository's G49 implementation; does not alter it.
"""
import itertools, math, sys
from pathlib import Path
import numpy as np
root=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[4])
sys.path.insert(0,str(root/'papers/gravity/gravity-49/reviews/audit-v4'))
import newmc as m
d=6
inds=np.arange(15,36,4)
tl=np.arange(27,56,4)
axes=np.vstack((np.eye(d),-np.eye(d)))*np.sqrt(d+2)
corners=np.array(list(itertools.product([-1,1],repeat=d)))*np.sqrt((d+2)/d)
nodes=np.vstack((np.zeros(d),axes,corners))
weights=np.r_[2/(d+2),np.full(2*d,d/(d+2)*2/(d+2)/(2*d)),np.full(2**d,d/(d+2)*d/(d+2)/2**d)]
assert abs(weights.sum()-1)<1e-14 and (weights>0).all()
# Three points per dimension integrate polynomials to degree five.
gh_nodes=np.array([-np.sqrt(3),0.,np.sqrt(3)])
gh_weights=np.array([1/6,2/3,1/6])
indices=np.array(list(itertools.product(range(3),repeat=d)))
G=gh_nodes[indices]; GW=np.prod(gh_weights[indices],axis=1)
# Independently verify every total-degree <=4 monomial (including constant).
def moment(p):
    if p%2:return 0.
    return float(math.prod(range(1,p,2)))
worst=0.
for exps in itertools.product(range(5),repeat=d):
    if sum(exps)>4:continue
    actual=np.sum(weights*np.prod(nodes**np.array(exps),axis=1))
    expect=math.prod(map(moment,exps))
    worst=max(worst,abs(actual-expect))
assert worst<1e-12
print('cubature nodes',len(nodes),'tensor nodes',len(G),'all moments residual',worst)
def center(x):
    """Return x with trace chi centred, sigma, S_min, ||w||^2."""
    xx=x.copy(); xx[inds]=0
    _,h,w=m.split(xx)
    W=w.T; W2=np.vdot(W,W).real
    H=(h@m.T.reshape(4,4)).reshape(6,2,2)
    mean=-np.sqrt(2)*np.array([np.vdot(W,u@W).real for u in H])/W2
    xx[inds]=mean
    return xx,1/np.sqrt(W2),np.linalg.norm(m.quad(xx))**2,W2
def pfs_at(xx,eta):
    # Build matrices affine in eta using same exact linear blocks. Independent
    # nominal tensor grid follows same implemented fermionic polynomial.
    P=m.linear(xx)
    L=np.stack([m.linear(u) for u in np.eye(44)[inds]])
    out=np.empty(len(eta),complex)
    for i,e in enumerate(eta):
        out[i]=m.pf(P+np.einsum('i,ijk->jk',e,L))
    return out
def average(xx,sig,v,nodes=nodes,weights=weights):
    ps=pfs_at(xx,np.sqrt(v)*sig*nodes)
    return np.dot(weights,ps),np.dot(weights,abs(ps))
def test(x,i):
    xx,sig,S,W2=center(x)
    rng=np.random.default_rng(49501300+i)
    max_action=0.
    for u in rng.normal(size=(8,6)):
        p=xx.copy();p[inds]+=sig*u
        direct=np.linalg.norm(m.quad(p))**2
        target=S+np.dot(u,u)/2
        max_action=max(max_action,abs(direct-target))
    assert max_action<1e-9
    # y enters only fundamental block; trace lambda rows pair only fundamental.
    for u in np.eye(44)[inds]:
        D=m.linear(u)
        assert np.max(abs(D[:56,:]))<1e-12 and np.max(abs(D[:,:56]))<1e-12
    P=m.linear(xx)
    assert np.max(abs(P[tl,:56]))<1e-12
    # test degree ≤4 in arbitrary straight-line directions from rational grid
    direction=rng.normal(size=6)
    v=np.array([-2.,-1,0,1,2])
    vals=pfs_at(xx,v[:,None]*sig*direction)
    # stable relative interpolation from values sampled at the 5 fixed nodes
    c=np.linalg.solve(np.vander(v,5,increasing=True),vals)
    tests=np.array([.37,1.27,-.83,3.1]);actual=pfs_at(xx,tests[:,None]*sig*direction)
    interp=np.polynomial.polynomial.polyval(tests,c)
    lineerr=max(abs(actual-interp))/max(abs(actual).max(),abs(interp).max(),1e-300)
    assert lineerr<1e-7
    # reconstruct three terms p0,p2,p4 by variance-scale polynomial interpolation.
    p0=m.pf(P)
    p1,abs1=average(xx,sig,1.)
    p2,abs2=average(xx,sig,2.)
    c4=(p2-2*p1+p0)/2
    c2=p1-p0-c4
    gh,absg=average(xx,sig,1.,G,GW)
    err=abs(gh-p1)/max(abs1,absg,1e-300)
    assert err<1e-8
    v_err=0.
    for vv in (.5,3.):
        av,absav=average(xx,sig,vv,G,GW)
        expect=p0+c2*vv+c4*vv**2
        v_err=max(v_err,abs(av-expect)/max(absav,abs(expect),1e-300))
    assert v_err<1e-8
    print(f'config {i} W2={W2:.8g} Smin={S:.9g} mean_trace={xx[inds]}')
    print(f'  max action discrepancy {max_action:.3g}, line quartic {lineerr:.3g}, GH cross-check {err:.3g}, variance polynomial {v_err:.3g}')
    print(f'  Pf contributions at sigma: p0={p0:.8g}, p2={c2:.8g}, p4={c4:.8g}, total={p1:.8g}, abs avg GH={absg:.8g}')
    # Check independent scale decomposition: p_j evaluated at λx carry λ^(36-4j).
    for lam in (.7,1.4):
        yy,s2,S2,W22=center(lam*x)
        a0=m.pf(m.linear(yy));a1,aabs1=average(yy,s2,1.);a2,aabs2=average(yy,s2,2.)
        a4=(a2-2*a1+a0)/2;a22=a1-a0-a4
        aa=np.array([a0,a22,a4])
        bb=np.array([p0,c2,c4])*lam**np.array([36,32,28])
        err_scale=max(abs(aa-bb))/max(abs(aa).max(),abs(bb).max(),aabs1,aabs2)
        assert err_scale<1e-8
        assert abs(S2-S*lam**4)<1e-8
        print(f'  scaling lambda={lam}: residual {err_scale:.3g}')
# ordinary generic fields; varied widths to avoid false precision on extreme rescaling
rng=np.random.default_rng(49501230)
v=np.array([0.52]*12+([0.063]*3+[0.34])*6+[.85]*8)
for i,x in enumerate(rng.normal(size=(3,44))*np.sqrt(v)):
    test(x,i)
