from mpmath import *
mp.dps=20
def rhostar(nu): # first zero of regular H5 spherical fn: tan(nu r)=nu tanh r
    return findroot(lambda r: atan(nu*tanh(r))+pi-nu*r, (pi+.8)/nu)
def x1(nu):
    # largest zero of K_{i nu}; x<nu
    f=lambda x: re(besselk(1j*nu,x))*exp(pi*nu/2)
    x=mpf(nu); s=sign(f(x)); 
    while True:
        y=x*mpf('0.97')
        if f(y)*f(x)<0: return findroot(f,(y,x),solver='anderson')
        x=y
for name,m2 in [('-4.45',-4.45),('8 KE',30-6*sqrt(33)),('p1 8',-5.9552),('p1 27',-6.2513),('p2 8',-6.7736),('p2 27',-7.1997)]:
    nu=sqrt(-4-mpf(m2)); r=rhostar(nu); x=x1(nu)
    print(name,'nu',nstr(nu,5),'pi/nu',nstr(pi/nu,5),'rho*',nstr(r,5),'max H L_-',nstr(1/sinh(r),5),'x1',nstr(x,5),'growth time/L',nstr(1/x,5))
