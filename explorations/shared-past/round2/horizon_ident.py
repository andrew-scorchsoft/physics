# Independent check of the sum identity and the Unruh match, own derivation.
from mpmath import mp, mpf, legenq, diff, nsum, quad, sqrt, pi, log
mp.dps=40
# Q_l by downward (Miller) recurrence; derivatives through (z^2-1)Q'_l = l(zQ_l-Q_{l-1}) and Legendre's equation
def Q(z,L=400):
    N=L+200; a=[mpf(0)]*(N+2); a[N]=mpf(10)**-200
    for l in range(N,0,-1): a[l-1]=((2*l+1)*z*a[l]-(l+1)*a[l+1])/l
    k=log((z+1)/(z-1))/2/a[0]; q=[x*k for x in a[:L]]
    d1=[-1/(z*z-1)]+[l*(z*q[l]-q[l-1])/(z*z-1) for l in range(1,L)]
    d2=[(l*(l+1)*q[l]-2*z*d1[l])/(z*z-1) for l in range(L)]
    return q,d1,d2
for z in (mpf('1.2'),mpf(2),mpf(3),mpf(10),mpf(200)):
    q=Q(z)
    print(mp.nstr(z,5),[mp.nstr(sum((2*l+1)*q[s][l]**2 for l in range(s,400))*(z*z-1)**(2*s+1),14) for s in (0,1,2)], 'includes l<s:',[mp.nstr(sum((2*l+1)*q[s][l]**2 for l in range(400))*(z*z-1)**(2*s+1),8) for s in (1,2)])
# electric case direct: horizon radial field squared -> r-dependence of alpha^3
M=mpf(1)
for r in (mpf('2.2'),4,6,30):
    r=mpf(r); E=lambda u:(1/(2*M*r))*(1-r*(r-2*M)/(r-M-M*u)**2)
    I=quad(lambda u:E(u)**2,[-1,0,0.9,1])/2; al=M/(r*r*sqrt(1-2*M/r)); red=sqrt(1-2*M/r)
    print(mp.nstr(r,4),'I*3r^3(r-2M)=',mp.nstr(I*3*r**3*(r-2),12),' flux of E:',mp.nstr(quad(E,[-1,0,.9,1]),3),' (I M^2... )/(r^2 red alpha^3)=',mp.nstr(I/(r**2*red*al**3)*M**3,12))
