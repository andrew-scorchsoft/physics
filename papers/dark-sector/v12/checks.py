"""Interval closure, rejected control and size of an omitted force term."""
from cosmology import HERE, B, R, NI, write, evolve
from numpy.polynomial.legendre import leggauss
import numpy as np

def main():
    rows=[]
    fits = np.genfromtxt(HERE/'fits.csv',names=True,delimiter=',')
    for row in fits[1:]:
        ell,c,ti = (row[k] for k in ('ell','c','ti'))
        at = evolve(ell,c,ti)
        d = 1-B-R-c
        A = d/(1-ti**2)
        C = c/d
        def reconstruct(n):
            t = at(n)
            h2 = t['h']**2
            p = -h2*(1+2*t['g']/3)-R*np.exp(-4*n)/3
            D = h2-B*np.exp(-3*n)-R*np.exp(-4*n)
            U = (D-p)/(2+C*np.exp(-3*n))
            return U, U+p, h2
        # These intervals avoid the stationary endpoint.
        for i,j in ((-1.2,-.8),(-.8,-.4),(-.4,0.)):
            nodes,weights=leggauss(32)
            n = i+(j-i)*(1+nodes)/2
            U,K,h2 = reconstruct(n)
            assert K.min()>0
            I = (j-i)/2*weights@np.sqrt(6*K/h2)
            Ui,Uj = reconstruct(i)[0],reconstruct(j)[0]
            def infer(A):
                return I/(2*abs(np.arccosh(np.sqrt(A/Ui))-np.arccosh(np.sqrt(A/Uj))))
            inferred = infer(A)
            assert abs(inferred/ell-1)<3e-8
            rows.append(dict(ell=ell,ti=ti,N1=i,N2=j,inferred=inferred,
                             fixed_A_times_1p1=infer(1.1*A)))
        if ell==40:
            vals=at(0.)
            tc,oc,u=vals['t'],vals['omega_c'],vals['u']
            fg = (oc+B/vals['h']**2)**.55
            print('Aligned linear velocity diagnostic',2*fg*u*tc/(3*ell*oc))
            print('Radial mass squared over H squared',
                  1.5*(vals['omega_U']+oc)*(3*tc**2-1)/ell**2)
            print('Minimum entropy change',-2*np.log(vals['ratio']))
    print('Largest interval relative error',max(abs(x['inferred']/x['ell']-1) for x in rows))
    write("closure.csv",rows)
if __name__=='__main__':
    main()
