"""Exact number-state checks for a free scalar in a periodic box.

Run with Python 3, standard library only. No momentum or occupation cutoff:
a density insertion recoils an occupied momentum to any required empty mode.
t is in hbar/E_R, E_R=hbar^2 k^2/(2m); momenta are in multiples of k.
"""
import argparse
import cmath
import csv
from collections import Counter, defaultdict
from math import comb, pi, sqrt

xp, xm, yp, ym = (1,0), (-1,0), (0,1), (0,-1)
qplus, qminus = (1,1), (-1,1)


def ket(*momenta):
    return {tuple(sorted(momenta)): 1.0}


def superpose(first, second, phase):
    vector = {s: a/sqrt(2) for s,a in first.items()}
    for s,a in second.items():
        vector[s] = phase*a/sqrt(2)
    return vector


def mixed(first, second, visibility):
    """Off-diagonal density matrix element is visibility/2 (real)."""
    return [((1+visibility)/2, superpose(first,second,1)),
            ((1-visibility)/2, superpose(first,second,-1))]


def recoil(vector, q):
    # D_q=sum_p a^dagger_p a_(p+q). The q=0 operator is total number.
    if q==(0,0):
        return {s:len(s)*a for s,a in vector.items()}
    result=defaultdict(complex)
    for state, amplitude in vector.items():
        counts=Counter(state)
        for p,n in counts.items():
            dest=(p[0]-q[0],p[1]-q[1])
            next_state=list(state)
            next_state.remove(p)
            next_state.append(dest)
            result[tuple(sorted(next_state))]+=amplitude*sqrt(n*(counts[dest]+1))
    return result


def energy(state):
    return sum(x*x+y*y for x,y in state)


def coherent_spectrum(vector,q,r):
    """Weights in <D_q(t)D_r(0)> indexed by the dimensionless energy transfer."""
    es={energy(s) for s in vector}
    assert len(es)==1
    e0=es.pop()
    left=recoil(vector,(-q[0],-q[1]))
    right=recoil(vector,r)
    weights=defaultdict(complex)
    for middle, amplitude in right.items():
        weights[energy(middle)-e0]+=left.get(middle,0).conjugate()*amplitude
    return weights


def spectrum(ensemble,q,r):
    total=defaultdict(complex)
    for w,v in ensemble:
        for e,amp in coherent_spectrum(v,q,r).items():
            total[e]+=w*amp
    return total


def moment(ensemble,function):
    return sum(w*abs(a)**2*function(s) for w,v in ensemble for s,a in v.items())


def ordered(weights,t):
    return sum(z*cmath.exp(-1j*e*t) for e,z in weights.items())


def test_retarded(pair,control,qs):
    # Any measured Fourier probe can be formed as a linear combination.
    error=0.
    for q in qs:
        for r in qs:
            ar=spectrum(pair,q,r); br=spectrum(pair,r,q)
            ac=spectrum(control,q,r); bc=spectrum(control,r,q)
            for t in (0, .11, .41, 1.13):
                change=1j*(ordered(ar,t)-ordered(br,-t)-ordered(ac,t)+ordered(bc,-t))
                error=max(error,abs(change))
    return error


def twirled_product(pair_probability):
    """Globally phase-average two local pure pair states with opposite signs."""
    local_amp = (sqrt(1-pair_probability), sqrt(pair_probability))
    by_number = defaultdict(dict)
    for x_pair, x_amp in enumerate(local_amp):
        for y_pair, y_amp in enumerate(local_amp):
            state = tuple(sorted([xp,xm]*x_pair+[yp,ym]*y_pair))
            by_number[len(state)][state] = x_amp*y_amp*(-1)**y_pair
    ensemble = []
    for vector in by_number.values():
        weight = sum(abs(amp)**2 for amp in vector.values())
        if weight:
            ensemble.append((weight, {s:a/sqrt(weight) for s,a in vector.items()}))
    return ensemble


def number_bounds(ensemble):
    mean = moment(ensemble,len)
    factorial4 = moment(ensemble,lambda s:24*comb(len(s),4))
    return mean,factorial4,mean-2*sqrt(factorial4/24)


def cases():
    a,b=ket(xp,xm),ket(yp,ym)
    classic=[(.25,ket(x,y)) for x in (xp,xm) for y in (yp,ym)]
    return {
        "opposite_pairs_minus":mixed(a,b,-1),
        "opposite_pairs_dephased":mixed(a,b,0),
        "opposite_pairs_plus":mixed(a,b,1),
        "opposite_pairs_plus_half":mixed(a,b,.5),
        "separable_excess_mimic":classic,
        "finite_leakage_entangled":[(.92,superpose(a,b,-1)),(.04,ket()),(.04,ket(xp,xm,yp,ym))],
        "finite_separable_number_twirl":twirled_product(.25),
        "opposite_pairs_imaginary":[(1.,superpose(a,b,1j))],
        "two_mode_NOON":mixed(ket(xp,xp),ket(xm,xm),1),
        "two_mode_dephased":mixed(ket(xp,xp),ket(xm,xm),0),
    }


def alternating_pair_sector(k):
    def basis(j):
        return tuple(sorted([xp,xm]*j+[yp,ym]*(k-j)))
    return {basis(j):(-1)**j/sqrt(k+1) for j in range(k+1)}


def test_large_sectors():
    for k in (1,2,8,25):
        vec=alternating_pair_sector(k)
        q=qminus
        w=coherent_spectrum(vec,q,(-q[0],-q[1]))
        dephased=[(abs(a)**2,{s:1.}) for s,a in vec.items()]
        other=spectrum(dephased,q,(-q[0],-q[1]))
        assert abs(w[0])<1e-12 and abs(w[4]-k)<1e-11
        assert abs(sum(other.values())-(2*k+k*(k-1)/3))<1e-10
        print("K",k,"ordinary structure factor, coherent/dephased",round(sum(w.values()).real,7),round(sum(other.values()).real,7))
    # The globally number-twirled separable product of two opposed squeezed
    # pairs decomposes as p_K=(K+1)(1-lambda^2)^2 lambda^(2K) in these vectors.
    # Direct number-basis calculation at mean occupation n=0.2 per mode.
    n=0.2; l2=n/(1+n)
    prob=total=total2=signal=0.
    for k in range(24):
        pk=(k+1)*(1-l2)**2*l2**k
        v=alternating_pair_sector(k)
        w=coherent_spectrum(v,qminus,(-qminus[0],-qminus[1]))
        prob+=pk; total+=pk*2*k; total2+=pk*(2*k)**2
        signal+=pk*sum(w.values()).real
    assert abs(prob-1)<1e-13 and abs(signal-total/2)<1e-12
    assert abs((total2-total**2)-8*n*(n+1))<1e-10
    print("separable fluctuating-N product: total, variance, S",total,total2-total**2,signal)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv",help="write diagnostic rows")
    args=parser.parse_args()
    states=cases(); rows=[]
    for name,ensemble in states.items():
        nq,falling,bound=number_bounds(ensemble)
        for q in (qplus,qminus,(2,0)):
            mq=(-q[0],-q[1])
            weights=spectrum(ensemble,q,mq)
            usual=sum(weights.values()).real
            anomalous=sum(spectrum(ensemble,q,q).values()).real
            rows.append(dict(state=name, qx=q[0], qy=q[1], mean_N=nq, factorial4=falling,
                             S_q=usual, anomalous_real=anomalous,
                             elastic=weights[0].real, recoil4=weights[4].real,
                             sep_lower_four_mode=(bound if q in (qplus,qminus) else "")))
    for label,v in (("minus",-1),("dephased",0),("plus",1),("plus_half",.5)):
        for q in (qminus,qplus):
            w=spectrum(states["opposite_pairs_"+label],q,(-q[0],-q[1]))
            assert abs(w[0]-(1+v))<1e-13 and abs(w[4]-1)<1e-13
            assert abs(sum(w.values())-(2+v))<1e-13
    for q in (qplus,qminus):
        s=spectrum(states["separable_excess_mimic"],q,(-q[0],-q[1]))
        assert abs(sum(s.values())-2.5)<1e-13
    for name,expected in (("finite_leakage_entangled",(2.,.96,1.6,1.16)),
                          ("finite_separable_number_twirl",(1.,1.5,.5,.75))):
        for q in (qplus,qminus):
            w=spectrum(states[name],q,(-q[0],-q[1]))
            measured=number_bounds(states[name])+(sum(w.values()).real,)
            assert all(abs(a-b)<1e-13 for a,b in zip(measured,expected))
        print(name, "mean N, factorial4, separable floor, S", *(round(x,7) for x in measured))
    for label,v in (("two_mode_NOON",1),("two_mode_dephased",0)):
        assert abs(sum(spectrum(states[label],(2,0),(2,0)).values())-v)<1e-13
    qs=[(i,j) for i in range(-2,3) for j in range(-2,3)]
    errors=[test_retarded(states["opposite_pairs_minus"],states["opposite_pairs_dephased"],qs),
            test_retarded(states["two_mode_NOON"],states["two_mode_dephased"],qs)]
    assert max(errors)<1e-13
    for row in rows:
        if (row["qx"],row["qy"])==qminus:
            print(row["state"],"S =",round(row["S_q"],7),"elastic/recoil",
                  round(row["elastic"],7),round(row["recoil4"],7))
    print("Largest change in retarded density responses for the two controls:",max(errors))
    # Illustrative, not a halo normalization.
    mass_ev=3e-20; speed_fraction=1e-3
    length=1.239841984e-6/(mass_ev*speed_fraction)
    mass_kg=mass_ev*1.78266192e-36
    tidal=4*pi*6.67430e-11*mass_kg/length**3
    print("Illustration: box metres, tidal scale [s^-2]",length,tidal)
    test_large_sectors()
    if args.csv:
        with open(args.csv,"w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader();writer.writerows(rows)


if __name__=="__main__":
    main()
