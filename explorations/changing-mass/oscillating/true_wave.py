"""True wave at rest for the oscillating and switching masses: u'' type equation in light-cone coordinates, G_uv = -mu G/2, G=1/2 on the cone."""
import numpy as np
def G(T,mu,n):
    L=T/2**.5; h=L/n; g=np.full(n+1,.5); i=np.arange(n)
    for a in range(n):
        new=np.empty(n+1); new[0]=.5
        t=(a+.5+i+.5)*h/2**.5; x=(a-i)*h/2**.5; q=mu(t,x)*h*h/8
        c=((1-q)*(g[1:]) - (1+q)*g[:-1])/(1+q)      # new[j+1] = (1-q)/(1+q) new[j] + c[j]
        f=(1-q)/(1+q); p=.5
        for j in range(n): p=f[j]*p+c[j]; new[j+1]=p
        g=new
    return g[-1]
if __name__=="__main__":
    print("check, uniform mass 1, tau 16:",G(16,lambda t,x:1+0*t,800),"exact .5 J0(16) = -0.08745")
    for T in (8,16,24,32,48): print("oscillating every 6, tau",T,[round(G(T,lambda t,x:1.+(np.floor(t/6)%2),n),5) for n in (600,1200)])
