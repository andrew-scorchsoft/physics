import mpmath as m
m.mp.dps=80
for t in [m.mpf('.17'),m.mpf('.5'),m.mpf(1),m.mpf(2),m.mpf(5)]:
    q=m.exp(-m.pi*t)
    for u in [m.mpc('.13','.04'),m.mpc('.7','-.07'),m.mpc('1.03','.17')]:
        theta=lambda n,z:m.jtheta(n,z,q)
        a=theta(3,0)**2*theta(3,u)**2-theta(4,0)**2*theta(4,u)**2-theta(2,0)**2*theta(2,u)**2
        b=theta(3,0)**2*theta(2,u)**2+theta(4,0)**2*theta(1,u)**2-theta(2,0)**2*theta(3,u)**2
        assert abs(a)<m.mpf('1e-70') and abs(b)<m.mpf('1e-70'),(a,b)
print('PASS: both ND annulus theta identities, 15 complex insertion/modulus combinations at 80 decimal digits')
