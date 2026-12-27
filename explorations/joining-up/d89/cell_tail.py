"""Stress-test linear penalties for ordinary Bell negativity. Small tails matter."""
import numpy as np
from cell import measure


def test(p,q,c,pair):
    # The input vacuum leaves |i> with probability p[i] and memory i.
    # Input psi leaves |i+1> with memory i (coherent) or a distinct flag.
    d = len(p)
    v = np.zeros((d,2*d,2))
    i = np.arange(d)
    v[i,i,0] = np.sqrt(p)
    v[i[1:],i[:-1],1] = c / np.sqrt(p[:-1])
    z = q-(v[:,:,1]**2).sum(axis=1)
    assert z.min() >= -1e-14
    v[i,d+i,1] = np.sqrt(np.maximum(z,0))
    w = i[1:] if pair else np.sqrt(i[1:])
    # Signal label j means |j,j> in the pair test and |j> otherwise.
    r,x,_,heat,n = measure(v,np.diag(w,1),i,i*pair)
    # Independent block calculation with no eigensolver
    t = p[1:]+q[:-1]
    denom = np.hypot(p[1:]-q[:-1],2*c)+t
    n2 = np.divide(np.maximum(c*c-p[1:]*q[:-1],0),denom,
                   out=np.zeros_like(denom),where=denom>0).sum()
    assert abs(n-n2)<1e-14 and abs(r-c@w)<1e-13
    gap = r*r/(1+heat)-x
    print(f'{r:.11g} {x:.11g} {heat:.11g} {n:.7g} {gap:.7g} {gap/n:.5f}')


if __name__ == '__main__':
    for pair in [False,True]:
        print('pair',pair,'r x heat(Q) N gap ratio')
        test(np.array([.96,.04,0]),np.array([.9,.07,.03]),
             np.array([.25,np.sqrt(.0012)]),pair)
        for m in [1,3,6,10,15,20,25,29]:
            i = np.arange(m+80)
            p = .5**np.minimum(i,m+1)*.7**np.maximum(i-(m+1),0)
            p /= p.sum()
            q = np.r_[p[1:],.7*p[-1]]*(1 if pair else i+1)
            q /= q.sum()
            c = np.sqrt(p[1:]*q[:-1])
            c[m] = (c[m]+np.sqrt(p[m]*q[m+1]))/2
            print('m',m,end=' ')
            test(p,q,c,pair)
