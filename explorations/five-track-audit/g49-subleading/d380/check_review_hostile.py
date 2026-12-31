"""Independent cube and asymptotic shell calculations (not a string amplitude)."""
import mpmath as mp
mp.mp.dps=45
F=lambda t:t*t*mp.log(t)/2-3*t*t/4
I=F(4)-3*F(3)+3*F(2)-F(1)
target=(44*mp.log(2)-27*mp.log(3))/2
assert abs(I-target)<mp.mpf('1e-42')
# Collapse one and then two of the cube integrations analytically, leaving a positive integral.
# ∫_v,w (u+v+w+1)^-1 is H(u+3)-2H(u+2)+H(u+1), H'=log t.
H=lambda t:t*mp.log(t)-t
cube=mp.quad(lambda u:H(u+3)-2*H(u+2)+H(u+1),[0,1])
assert abs(cube-target)<mp.mpf('1e-42')
phi=lambda x:mp.exp(-x)*(-mp.expm1(-x))**3
lap=mp.quad(lambda x:phi(x)/x**3,[0,1,mp.inf])
assert abs(lap-target)<mp.mpf('1e-42')
print("Independent positive cube integral:",mp.nstr(cube,40))

# Complex Re z>0 fixture: use λ-contour directly versus entire t integral.
z=mp.mpc('0.07','0.025')
L=mp.mpf('1.3')
direct=z*mp.quad(lambda t:phi(z*t)/t**3,[L,10,100,500,2000])
entire=z**3*(cube-mp.quad(lambda u:phi(z*L*u)/(z*L*u)**3,[0,1])*z*L)
assert abs(direct-entire)<mp.mpf('1e-40')

# Shell asymptotic independent exact v primitive for an arbitrary positive a.
for a in [mp.mpf('0.5'),mp.mpf('1.7')]:
    for R in [mp.mpf(1000),mp.mpf(10000),mp.mpf(100000)]:
        def integrand(x):
            A=R-x
            c=mp.sqrt(A*A/4+x*A)
            # Rationalised log avoids atanh(1) at tiny x.
            v=A/2-x
            # c^2-v^2=2Ax-x^2 exactly
            logratio=2*mp.log(c+v)-mp.log(x*(2*A-x))
            return mp.exp(-a*x)*logratio/(2*c)
        J=6*mp.quad(integrand,[0,1,10,R/3])
        observed=a*R*J/6-mp.log(R)
        expected=mp.euler+mp.log(a/2)
        print("a,R,subleading constant",a,R,mp.nstr(observed,15),"target",mp.nstr(expected,15))
    assert abs(observed-expected)<mp.mpf('0.001')
print("Independent hostile review passed.")
