"""Independent calculations of the energy bound, disk data and commutator.

Dimensionless A=1, C_T=48/pi^2. No metric data enter the interval minimum.
The radial calculation uses the positive-frequency solution directly.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
A = 1.
CT = 48/(np.pi**2*A)
def write(name,rows):
    with (HERE/name).open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow(rows[0])
        for row in rows[1:]:
            w.writerow([f'{x:.14g}' if isinstance(x,(float,np.floating)) else x for x in row])

def integrate(f,a,b):
    if a>=b: return 0.
    return quad(f,a,b,epsabs=1e-12,epsrel=1e-11,limit=160)[0]

def F(t): return t*np.exp(-t*t)
def P(t): return (1-2*t*t)*np.exp(-t*t)
def minimum(t,z,shift=0.):
    # Adding a constant to P on this interval adds a linear primitive.
    mean=integrate(F,t-z,t+z)/(2*z)
    return A/4*integrate(lambda s:(F(s)+shift*(s-t)-mean)**2,t-z,t+z)

nodes,weights=leggauss(144)
q=9*(nodes+1)
wq=9*weights
p=q*q*np.exp(-q*q/4)/(4*np.sqrt(np.pi))
rho=CT*np.pi*q**3/48
def bulk(t,z):
    modes=2*wq*p*np.exp(-1j*q*t)
    kernel=A*z*z*spherical_jn(1,q*z)/q
    hz=A*z*np.sin(q*z)/q
    return np.real(modes@kernel),np.real(modes@(-1j*q*kernel)),np.real(modes@hz)
def radial(t,Z):
    zz=Z*(nodes+1)/2
    ht,hz=np.array([bulk(t,z)[1:] for z in zz]).T
    return Z/2*weights@((ht**2+hz**2)/(2*A*zz**2))
def run_interval():
    rows=[('t','Z','minimum','radial','abs_difference','response','spectral_wave',
           'abs_wave_difference','flux_residual','full_packet_energy')]
    whole=wq@(q*p*p/rho)
    assert abs(whole-A/4*integrate(lambda x:F(x)**2,-12,12))<1e-13
    for t in [0.,.35,1.25,-.72]:
        for z in [.15,.35,.8,1.3,2.,3.,5.]:
            h,ht,hz=bulk(t,z)
            em,er=minimum(t,z),radial(t,z)
            # Exactly quadratic in the offset, so a unit centred difference is exact.
            dh=(minimum(t,z,1.)-minimum(t,z,-1.))/2
            dt=1.e-4
            mt=(minimum(t-2*dt,z)-8*minimum(t-dt,z)+8*minimum(t+dt,z)-minimum(t+2*dt,z))/(12*dt)
            flux=abs(mt-ht*hz/(A*z*z))
            assert abs(er-em)<1e-12 and abs(h-dh)<1e-12 and flux<2e-11
            assert em<=whole+1e-13
            rows.append((t,z,em,er,abs(em-er),dh,h,abs(h-dh),flux,whole))
    write('energy.csv',rows)
    print('Packet energy and largest mass, response and flux errors',
          whole, np.max(np.array(rows[1:])[:,[4,7,8]],axis=0))

def disk(s,c,a):
    x=(s-c)/a
    return 8/(3*np.pi*a)*max(0.,1-x*x)**1.5
def negder(s,c,a):
    x=(s-c)/a
    return 8*x/(np.pi*a*a)*np.sqrt(max(0.,1-x*x))
def gram(a,b):
    lo=max(a[0]-a[1],b[0]-b[1])
    hi=min(a[0]+a[1],b[0]+b[1])
    val=integrate(lambda s:negder(s,*a)*negder(s,*b),lo,hi)
    if a==b:
        np.testing.assert_allclose(val,256/(15*np.pi**2*a[1]**3),rtol=1e-11)
    return val

def run_disks():
    # Nested windows of lengths 2,1,1/2,..., fully covering I=[-1,1] at each level.
    rows=[('level','n','minimum','fraction','gram_condition','single_disk_check','odd_signal_max_reading')]
    full=minimum(0,1)
    ds=[]
    prev=0.
    for lev in range(5):
        a=1./2**lev
        ds+= [(-1+(1+2*j)*a,a) for j in range(2**lev)]
        b=np.array([integrate(lambda s:disk(s,c,r)*P(s),c-r,c+r) for c,r in ds])
        g=np.array([[gram(d1,d2) for d1 in ds] for d2 in ds])
        cost=A/4*b@np.linalg.solve(g,b)
        single=45/(64*CT)*b[0]**2
        if lev==0: assert abs(cost-single)<1e-13
        assert prev-1e-12<=cost<=full+1e-12
        prev=cost
        odd=max(abs(integrate(lambda s:disk(s,0.,r)*(4*s**3-6*s)*np.exp(-s*s),-r,r))
                for _,r in ds)
        assert odd<1e-13
        rows.append((lev,len(ds),cost,cost/full,np.linalg.cond(g),single,odd))
    write('disks.csv',rows)
    print('Fraction with 1, 3, 7, 15 and 31 disks', [r[3] for r in rows[1:]])

def run_bracket():
    # Gaussian cutoff exp(-(q/Lambda)^2). Evaluate the imaginary part divided by A.
    # Compare to the analytic distribution away from either wavefront.
    rows=[('cutoff','z','w','tau','spectral','limit','abs_difference')]
    zz,ww=.7,1.1
    x,weights=leggauss(20)
    for cut in [20,40,80,160]:
        grid=2*np.arange(int(3*cut))[:,None]+x+1
        coeff=grid**3/(np.pi*A)
        kernels=zz**2*ww**2*A*A*spherical_jn(1,grid*zz)*spherical_jn(1,grid*ww)/grid**2
        for tau in [.2,.7,1.25,2.1,-.7]:
            actual=-2/A*np.sum(weights*coeff*kernels*np.sin(tau*grid)*np.exp(-(grid/cut)**2))
            limit=-(zz**2+ww**2-tau**2)*np.sign(tau)/4 if abs(zz-ww)<abs(tau)<zz+ww else 0.
            rows.append((cut,zz,ww,tau,actual,limit,abs(actual-limit)))
    assert max(r[-1] for r in rows[-5:])<2.1e-5
    write('bracket.csv',rows)
    print('Cutoff 160',rows[-5:])

if __name__=='__main__':
    run_interval()
    run_disks()
    run_bracket()
