import mpmath as m
m.mp.dps=25
C=(2*m.pi)**11/2
def g_form(X,co=(m.mpf(53)/4,-154,-m.mpf(27)/4,-m.mpf(11)/2)):
    q=m.exp(-2*m.pi**2/X);t2,t3,t4=[m.jtheta(i,0,q)**4 for i in(2,3,4)];Q=q*q
    E=1-24*m.nsum(lambda n:n*Q**n/(1-Q**n),[1,m.inf])
    return t2/16*(co[0]*t3*t4+co[1]*t2*t2/256+co[2]*(t3+t4)/2*E+co[3]*E*E)
if __name__=='__main__':
  for X,v in ((2,15582.377178),(3.5,1069271.9008),(4,2155689.3755),(4.5,3692292.1812),(5,5602528.8918),(5.5,7708744.049)):
    X=m.mpf(X);p=C*g_form(X);print(X,m.nstr(p,13),v,m.nstr(v/p-1,4))
  for X in (6,8,10,12,16,20,30): print(X,m.nstr(C*g_form(m.mpf(X)),8))
