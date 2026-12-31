"""D373: flat pure-reference annulus spin factors (not a full SFT vertex)."""
import mpmath as mp
mp.mp.dps=65
from itertools import product

def theta(n,z,t):
    return mp.jtheta(n,mp.pi*z,mp.exp(-mp.pi*t))
# Independent direct characteristics. theta_1 differs by minus sign from
# theta[1/2,1/2] defined with + b, theta_2/3/4 agree.
def direct(n,z,t):
    a,b={1:(mp.mpf('.5'),mp.mpf('.5')),2:(mp.mpf('.5'),0),3:(0,0),4:(0,mp.mpf('.5'))}[n]
    return (-1 if n==1 else 1)*sum(mp.exp(-mp.pi*t*(k+a)**2+2j*mp.pi*(k+a)*(z+b)) for k in range(-55,56))
def close(a,b,tol=mp.mpf('1e-48')):
    return abs(a-b)<tol*(1+abs(a)+abs(b))

def spin_nd(z,e,t,fn=theta):
    th=lambda n,x:fn(n,x,t)
    a=(mp.mpf('.5')+e)*z;b=(mp.mpf('.5')-e)*z
    return sum(s*th(n,0)**2*th(n,a)*th(n,b) for n,s in [(2,-1),(3,1),(4,-1)])
def spin_normal(z,e,t,fn=theta):
    th=lambda n,x:fn(n,x,t)
    a=(mp.mpf('.5')+e)*z
    return sum(s*th(n,0)*th(n,z)*th(n,a)**2 for n,s in [(2,-1),(3,1),(4,-1)])

for ts,ys in [('0.37','0.12'),('0.8','0.17'),('1.7','0.45')]:
    t=mp.mpf(ts); z=mp.mpf(ys)*1j
    th=lambda n,x:theta(n,x,t)
    for es in ['0','0.03','-0.13','0.22']:
        e=mp.mpf(es)
        for n in range(1,5):
            assert close(theta(n,z,t),direct(n,z,t))
        sn=spin_nd(z,e,t); kin=spin_normal(z,e,t)
        assert close(sn,spin_nd(z,e,t,direct))
        assert close(kin,spin_normal(z,e,t,direct))
        assert close(sn,2*th(1,z/2)**2*th(1,e*z)**2)
        assert close(kin,-2*th(1,z/2)**2*th(1,e*z)*th(1,(1+e)*z))
        assert close(sn,spin_nd(z,-e,t))
    assert close(spin_nd(z,0,t),0)
    assert close(spin_normal(z,0,t),0)
    dtheta=mp.diff(lambda x:th(1,x),0)
    assert close(mp.diff(lambda e:spin_nd(z,e,t),0),0)
    expect=4*th(1,z/2)**2*z**2*dtheta**2
    assert close(mp.diff(lambda e:spin_nd(z,e,t),0,2),expect)
    assert abs(expect)>mp.mpf('1e-5')
    assert close(mp.diff(lambda e:spin_normal(z,e,t),0),-2*th(1,z/2)**2*z*dtheta*th(1,z))
    # Swap the BCC order / choose pure reference on the opposite boundary.
    # At e=0 this is CP (5.23) D formula with its correct odd theta sign.
    u=-z/2
    common=mp.exp(mp.pi*t/2-2j*mp.pi*u) # square of tau/2 multiplier
    cp_D=th(3,0)**2*th(2,z/2)**2+th(4,0)**2*th(1,z/2)**2-th(2,0)**2*th(3,z/2)**2
    assert close(spin_nd(1j*t-z,0,t),common*cp_D)
    assert close(cp_D,0)
    # Both matter excitations carry same even spin numerator; H neutrality excludes crosses.
    # Model-independent local charge algebra from nu_i=(1/2+e,1/2-e).
    eps=mp.mpf('.07')
    for pol in [-1,1]:
        q=(eps+mp.mpf('.5')*pol,-eps-mp.mpf('.5')*pol)
        images=[(q[0]-pol,q[1]),(q[0],q[1]+pol)]
        for x in images:
            mags=sorted(map(abs,x))
            assert all(close(a,b) for a,b in zip(mags,(mp.mpf('.5')-eps,mp.mpf('.5')+eps)))
        for a,b in product(range(2),repeat=2):
            assert all(close(images[a][k]-images[b][k],0) for k in range(2))==(a==b)
print('PASS: explicit theta characteristic sums, zero/first active marks, nonzero second mark, normal mark, opposite spectator and excited-charge neutrality.')
