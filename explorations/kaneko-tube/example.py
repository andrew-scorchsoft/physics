"""Exact example. No external data. All coordinates in millionths of ell_k."""
from fractions import Fraction as Q
from math import comb, log, sqrt
from collections import Counter
from statistics import median

S = 10**6
LO, HI = 13383000, 13384000
assert Q(LO, S)**4 < Q(24*4200, 1)/Q('3.14160')
assert Q(HI, S)**4 > Q(24*4200, 1)/Q('3.14159')
# Receiver xy, helper xy. The last coordinate is assigned below.
XY = [
    (2639000,0,2662000,0),
    (2539797,312911,2562624,315724),
    (2402506,611068,2424797,616737),
    (2228139,889155,2249501,897680),
    (2018491,1141690,2038511,1153013),
    (1776242,1363116,1794488,1377119),
    (1505053,1547933,1521086,1564424),
    (1209653,1690852,1223035,1709558),
    (895920,1786989,906228,1807549),
    (570933,1832102,577775,1854060),
    (242990,1822876,246029,1845674),
    (-78416,1757251,-79441,1780228),
    (-382698,1634804,-387941,1657198),
    (-658374,1457170,-667844,1478130),
    (-893381,1228508,-906908,1247110),
    (-1075571,955965,-1092762,971244),
    (-1193407,650123,-1213605,661126),
    (-1236925,325358,-1259168,331209),
    (-1199000,0,-1222000,0)]
RULES = ['1 -11.162625 34.121125 -54.2645 47.01 -16.704',
         '1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331']


def weights(line):
    a = list(map(Q, line.split()))
    f0 = 3*sum(y*sum(Q(1,j) for j in range(1,k+1)) for k,y in enumerate(a))
    e = Q(3,100)
    return [e/f0 * sum(y*comb(n,k)*e**k*(1-e)**(n-k)
                       for k,y in enumerate(a[:n+1])) for n in range(12)]


def geometry():
    caps = []
    for i,(x,y,u,v) in enumerate(XY):
        t = 7520000 + i*200000
        w = 0 if i < 7 else 1 if i < 13 else 2
        mid = t//200000*200000+100000
        start = 7500000+w*1250000
        assert start <= mid < start+1250000 and start < t < start+1250000
        for helper in [False,True]:
            time,a,b = (t-30000,u,v) if helper else (t,x,y)
            assert time > HI//2
            # Spatial projection alone certifies spacelike separation across bins.
            for j,tt,aa,bb in caps:
                if i != j:
                    assert (a-aa)**2+(b-bb)**2 > (time-tt)**2
            caps.append((i,time,a,b))
            for z in [30000,30040]:
                r2 = a*a+b*b+z*z
                assert r2 < min(time-100000,LO-time)**2
                if helper:
                    assert 25*r2 > (2*(HI-time)+1500000)**2
                else:
                    assert 25*r2 < (2*(LO-time)+1500000)**2
                assert (6680000-z)**2 > (time-6690000)**2
        # At the same i, the only incoming non-source points can be helpers.
        # For all signs and all distinct z indices, verify exactly who sees whom.
        for j in range(40):
            for h in range(9+w):
                for sign in [-1,1]:
                    d2 = (x-u)**2 + (y-v)**2 + (sign*(30000+j)+30000+h)**2
                    assert d2 != 30000**2 and (d2 < 30000**2) == (sign < 0)
    assert (6690000-100000) < 6680000 < min(6690000,LO-6690000)


def results(U, case):
    # Cloud 1 stays fixed. Each nonzero shift modifies the first two bins
    # of window 7 in opposite directions. All other bins have 20 of each.
    shifts = ((2,-2,0),(2,-1,-1))[case]
    K2, R2, pooled, by_cloud = [], [], [], []
    pos = U[0]
    for w,(n,nb) in enumerate([(9,7),(10,6),(11,6)]):
        neg = U[n] + n*U[0]**2
        assert neg < 0 < pos+neg
        bins = []
        raw = [[] for _ in shifts]
        for i in range(nb):
            samples = []
            for cloud,delta in enumerate(shifts):
                m = 20 + (delta*(1-2*i) if w==2 and i<2 else 0)
                sample = [pos]*m+[neg]*(40-m)
                raw[cloud].extend(sample)
                samples.extend(sample)
            pooled.append(Counter(samples))
            bins.append(sum(median(samples[j:j+40]) for j in (0,40,80))/3)
        by_cloud += [Counter(x) for x in raw]
        k2 = sum(x*x for x in bins)/nb
        r2 = (pos**2+neg**2)/2
        assert all(sum(y*y for y in x)/len(x)==r2 for x in raw)
        k,a = (pos+neg)/2,(pos-neg)/2
        assert k2 == k*k + (a*a/27 if case and w==2 else 0)
        K2.append(k2)
        R2.append(r2)
    assert R2[0] < R2[1] < R2[2]
    assert K2[0] > K2[1]
    assert (K2[1] < K2[0] < K2[2]) if case else (K2[0] > K2[1] > K2[2])
    for name,squares in [('K',K2),('R',R2)]:
        print(case,name,' '.join(f'{sqrt(x):.8f}' for x in squares),
              'slope',f'{log(float(squares[2]/squares[0]))/5:+.7f}')
    return pooled,by_cloud


if __name__=='__main__':
    geometry()
    for rule in RULES:
        print(len(rule.split()),'layers')
        U = weights(rule)
        left = results(U,0)
        right = results(U,1)
        assert left == right
