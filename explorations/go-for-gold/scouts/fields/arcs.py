import numpy as np, drgt_amp as D
D.SGN=-1.0; D.NRM=2.0
def A(t,l1,l2,c3,d5,R=60.,n=24):
    """(1/2) contour integral of [M_{l1 l2}+M_{l1,-l2}]/(s-2+t/2)^3, eq (12)"""
    c=2-t/2; th=2*np.pi*(np.arange(n)+.5)/n; tot=0
    for x in th:
        z=R*np.exp(1j*x); s=c+z
        f=D.amp(s,t,l1,l2,c3,d5)+D.amp(s,t,l1,-l2,c3,d5)
        tot+=f/z**2
    return tot/n/2
if __name__=="__main__":
    for c3,d5 in((0.,0.),(.3,-.1)):
        a00=2/9*(7-6*c3-18*c3**2+48*d5);a0p=(91-312*c3+432*c3**2+384*d5)/48;app=(7-24*c3**2+48*d5)/8
        for (l1,l2,a) in((0,0,a00),(0,1,a0p),(1,1,app),(0,2,None),(1,2,None),(2,2,None)):
            v0=A(-1e-9,l1,l2,c3,d5); print(c3,d5,l1,l2,"A(0)=",np.round(v0,6),"paper",a, " slope(-200)", (A(-200.,l1,l2,c3,d5,R=900)/-200).real)
        print("paper slopes",(1-4*c3+36*c3**2+64*d5)/6,(1+24*c3+144*c3**2+384*d5)/96,9*(1-4*c3)/64)
