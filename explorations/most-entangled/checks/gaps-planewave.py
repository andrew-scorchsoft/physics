"""Independent check of the edge area and 4-volume of the two-tip diamond, using an EXACT vacuum solution: the plane wave
ds^2 = 2du dv + kap(x^2-y^2)du^2 + dx^2+dy^2, whose light cones are known in closed form.  Tips at t=-1,+1 on the axis.
det g=-1.  E^2=B^2=kap^2/2.  Prints the kap^2 coefficients divided by 4pi, beside the prediction of the mode calculation."""
from mpmath import mp, mpf, quad, sqrt, sinh, sin, cosh, cos, coth, cot, pi, taylor, diff
mp.dps=40; a=1/sqrt(mpf(2))
def S(k,w):  # sum of the two cone coefficients and its u-derivative for 'spring constant' k (k>0 cosh type, k<0 cos type)
    s=sqrt(abs(k))
    f=(lambda z:s*coth(s*z)) if k>0 else (lambda z:s*cot(s*z)); g=(lambda z:-(s/sinh(s*z))**2) if k>0 else (lambda z:-(s/sin(s*z))**2)
    return f(a+w)+f(a-w), g(a+w)-g(a-w), f(a+w), g(a+w)
def geo(k):
    V=2*pi*quad(lambda w:1/sqrt(S(k,w)[0]*S(-k,w)[0]),[-a,0,a])
    def dens(w,th):
        A,dA,f,df=S(k,w); B,dB,g,dg=S(-k,w); X=2*sqrt(a/A); Y=2*sqrt(a/B); c,s=cos(th),sin(th)
        x,y=X*c,Y*s; xu,yu=-x*dA/(2*A),-y*dB/(2*B); xt,yt=-X*s,Y*c
        # v on the cone of p
        vu=-(x*xu*f+y*yu*g)-(x*x*df+y*y*dg)/2; vt=-(x*xt*f+y*yt*g)
        guu=2*vu+k*(x*x-y*y)+xu**2+yu**2; gut=vt+xu*xt+yu*yt; gtt=xt**2+yt**2
        return sqrt(guu*gtt-gut**2)
    Ar=4*quad(lambda w:quad(lambda th:dens(w,th),[0,pi/2]),[-a,0,a])
    return Ar,V
mp.dps=22
A0,V0=4*pi,2*pi/3
out=[]
for k in (mpf('0.02'),mpf('0.04')):
    A,V=geo(k); out.append(((A-A0)/(4*pi*k**2),(V-V0)/(4*pi*k**2)))
rich=[(4*x-y)/3 for x,y in zip(*out)]   # next term is kap^4 -> relative kap^2
print('dA/(4pi kap^2)  ',mp.nstr(rich[0],10),'  predicted (E^2 only) ',mp.nstr(mpf(2)/135/2,10))
print('dV4/(4pi kap^2) ',mp.nstr(rich[1],10),'  predicted ',mp.nstr((mpf(17)/3780+mpf(1)/1260)/2,10),'  from the final line of 1904.01034: ',mp.nstr((mpf(2032)+720)/453600/2,10))
