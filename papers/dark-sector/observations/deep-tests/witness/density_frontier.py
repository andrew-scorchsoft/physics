"""Fourier-density separability bound, numerical Fock checks and sensitivity.

Run python density_frontier.py --output . with numpy and scipy installed.
"""
import argparse
import csv
from collections import defaultdict
from itertools import product
from math import ceil, comb, log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar


MODES = ((1,0),(-1,0),(0,1),(0,-1))
DIAGONALS = ((1,1),(-1,1))
AXES = ((2,0),(0,2))
WAVES = DIAGONALS+AXES


def pure_product(left, right):
    return {x+y:a*b for x,a in left.items() for y,b in right.items()}


def normalised(vector):
    norm = sqrt(sum(abs(z)**2 for z in vector.values()))
    return {s:z/norm for s,z in vector.items()}


def shifted_power(vector, q):
    """Full recoil out of the input subspace; never project D before squaring."""
    output_modes = list(MODES)
    destinations = []
    for px,py in MODES:
        destination = (px-q[0],py-q[1])
        if destination not in output_modes:
            output_modes.append(destination)
        destinations.append(output_modes.index(destination))
    result = defaultdict(complex)
    for state, amplitude in vector.items():
        counts = list(state)+[0]*(len(output_modes)-len(MODES))
        for origin, dest in enumerate(destinations):
            if counts[origin]:
                factor = sqrt(counts[origin]*(1+counts[dest]))
                final = counts.copy()
                final[origin] -= 1
                final[dest] += 1
                result[tuple(final)] += factor*amplitude
    return sum(abs(amp)**2 for amp in result.values())


def moments(ensemble):
    """N, N squared, tagged C, within-group imbalance, all 4 full powers."""
    stats = np.zeros(8)
    for weight,vector in ensemble:
        for (a,b,c,d),amplitude in vector.items():
            prob = weight*abs(amplitude)**2
            n = a+b+c+d
            stats[:4] += prob*np.array([n,n*n,(a+b)*(c+d),(a-b)**2+(c-d)**2])
        stats[4:] += weight*np.array([shifted_power(vector,q) for q in WAVES])
    return stats


def frontier(n, c):
    """Rationalised form for the boundary, including the overdispersed branch."""
    if n==0 or c>=n*n/4:
        return n/2
    return n/2 + (n*n-4*c)/(2*(n+c+sqrt(c*(c+2*n+4))))


def unpack(stats):
    n,n2,c,imbalance,s1,s2,ax,ay = stats
    u = n2/2-2*(ax+ay-2*n)
    assert abs((u-c)-imbalance/2) < 3e-9*max(1,n)
    return n,c,max(u,0.),(s1+s2)/2


def squeezed(mean_group, sign, cutoff=28):
    """Local two-mode squeezed vacuum with a finite numerical tail."""
    r = sqrt(mean_group/(mean_group+2))*sign
    return normalised({(j,j):r**j for j in range(cutoff+1)})


def opposite_pairs(k):
    return normalised({(j,j,k-j,k-j):(-1.)**j for j in range(k+1)})


def loss_ensemble(vector, efficiencies):
    """Kraus operators labelled by the four independent lost occupancies."""
    by_environment = defaultdict(dict)
    for state,amp in vector.items():
        for lost in product(*(range(n+1) for n in state)):
            left = tuple(n-l for n,l in zip(state,lost))
            probability = 1.
            for n,l,eta in zip(state,lost,efficiencies):
                probability *= comb(n,l)*(1-eta)**l*eta**(n-l)
            by_environment[lost][left] = amp*sqrt(probability)
    ensemble = []
    for vector in by_environment.values():
        weight = sum(abs(z)**2 for z in vector.values())
        if weight:
            ensemble.append((weight,normalised(vector)))
    assert abs(sum(p for p,_ in ensemble)-1)<1e-10
    return ensemble


def checks():
    rng = np.random.default_rng(10973)
    basis = list(product(range(3),repeat=2))
    def random_local():
        z = rng.standard_normal(len(basis))+1j*rng.standard_normal(len(basis))
        # Unequal distributions within +/- and across group choices.
        tilt = rng.uniform(-1.5,1.5,2)
        return normalised({s:amp*np.exp(np.dot(tilt,s)) for s,amp in zip(basis,z)})
    margins = []
    for _ in range(100):
        weights = rng.dirichlet(np.ones(3))
        ensemble = [(w,pure_product(random_local(),random_local())) for w in weights]
        n,c,u,s = unpack(moments(ensemble))
        margins.append(s-frontier(n,c))
        assert s+1e-10>=frontier(n,c)>=frontier(n,u)-1e-10
    print("Asymmetric finite-Fock product mixtures tested:",len(margins),"; smallest margin:",min(margins))
    vacuum = {(0,0,0,0):1.}
    rows = []
    for name,left,right,p in (("unequal squeezed groups",.4,1.6,1.),
                               ("balanced squeezed groups",1.,1.,1.),
                               ("overdispersed mixture",1.6,1.6,.4),
                               ("one occupied group",0.,1.,1.)):
        local = pure_product(squeezed(left,1),squeezed(right,-1))
        n,c,u,s = unpack(moments([(p,local),(1-p,vacuum)]))
        limit = frontier(n,c)
        rows.append(dict(case=name,mean_N=n,tag_C=c,density_U=u,Sbar=s,separable_floor=limit))
        assert abs(s-limit)<3e-8
    for k in (1,2,4,8,25):
        n,c,u,s = unpack(moments([(1,opposite_pairs(k))]))
        assert abs(s-k)<1e-10 and abs(c-2*k*(k-1)/3)<1e-9
        rows.append(dict(case=f"entangled K={k}",mean_N=n,tag_C=c,density_U=u,Sbar=s,
                         separable_floor=frontier(n,u)))
    k,eta = 2,.73
    n,c,u,s = unpack(moments(loss_ensemble(opposite_pairs(k),[eta]*4)))
    assert np.allclose([n,c,u,s],[4*eta,4*eta**2/3,4*eta**2/3+2*eta*(1-eta),
                                  4*eta-2*eta**2])
    # Each mode's local pure loss preserves group separability.
    separated = pure_product(squeezed(.45,1,4),squeezed(.8,-1,4))
    n,c,u,s = unpack(moments(loss_ensemble(separated,[.1,.99,.43,.77])))
    assert s>=frontier(n,c)>=frontier(n,u)-1e-10
    rows.append(dict(case="separable unequal losses",mean_N=n,tag_C=c,density_U=u,Sbar=s,
                     separable_floor=frontier(n,u)))
    return rows


def loss_table():
    rows = []
    for k in (1,2,4,8,25,100):
        n,c = 2*k,2*k*(k-1)/3
        def margin(eta,screen):
            detected = eta*n
            u = eta**2*c + (eta*(1-eta)*n/2 if screen else 0)
            measured = eta*n-eta**2*n/2
            return frontier(detected,u)-measured
        def threshold(screen):
            return 0. if margin(1e-6,screen)>0 else brentq(lambda e:margin(e,screen),1e-6,1)
        rows.append(dict(K=k,N=n,tag_threshold=threshold(False),density_threshold=threshold(True),
                         ideal_margin=margin(1.,True)))
    assert abs(rows[0]["density_threshold"]-1/sqrt(2))<1e-10
    return rows


def shot_table():
    # Exact trigonometric quadrature; integrands have frequencies below 64.
    xy = 2*np.pi*np.arange(64)/64
    x,y = np.meshgrid(np.cos(xy),np.cos(xy))
    weight = (x-y)**2
    assert abs(weight.mean()-1.)<1e-12
    diag = 2+2*x*y
    upper = 10-8*(x*x+y*y)
    def stats(eta,lam):
        b = (lam-1)**2/(4*lam)
        a = 1-1/(2*lam)
        zero,one,two = 1/lam,1-a+b/2+1/lam,diag-2*a+b*upper+1/lam
        def average(power):
            return ((1-eta)**2*zero**power+2*eta*(1-eta)*one**power
                    +eta**2*np.mean(weight*two**power))
        mean = average(1)
        return mean,sqrt(average(2)-mean**2)
    rows=[]
    for eta in (1.,.95,.9,.85,.8,.75,.72):
        def noise_ratio(lam):
            mu,sigma=stats(eta,lam)
            return mu/sigma
        fitted = minimize_scalar(noise_ratio,bounds=(1.001,80.),method="bounded").x
        mu,sigma = stats(eta,fitted)
        rows.append(dict(efficiency=eta,weight_lambda=fitted,mean_W=mu,sd_per_trial=sigma,
                         five_standard_errors_trials=ceil(25*(sigma/mu)**2)))
    # Exact ideal counting benchmark with a preselected lambda=4.
    mu,sigma=stats(1.,4.)
    assert abs(mu+.5)<1e-12 and abs(sigma**2-419/64)<1e-10
    assert ceil(11**2*log(1/2.87e-7)/(2*.5**2))==3646
    return rows


def write_csv(path,rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path("."))
    args=parser.parse_args()
    for name,rows in (("frontier",checks()),("loss",loss_table()),("sampling",shot_table())):
        write_csv(args.output/(name+".csv"),rows)
        for row in rows:
            print(name, " ".join(f"{k}={v:.8g}" if isinstance(v,float) else f"{k}={v}"
                                 for k,v in row.items()))
