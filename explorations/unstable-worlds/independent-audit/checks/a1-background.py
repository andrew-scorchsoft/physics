"""Background: flag metric, flux, L, Sigma; all from dark.tex but re-checked numerically in core.py"""
import numpy as np, mpmath as mp
mp.mp.dps=40
def Sigma(A):   # A = (alpha_1^2,alpha_2^2,alpha_3^2)
    e1=sum(A); e2=A[0]*A[1]+A[0]*A[2]+A[1]*A[2]; e3=A[0]*A[1]*A[2]
    return (-(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9 - mp.mpf(4)/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3
            +12*(-15*e1**2+64*e2)*e3**2)
def A_of_s(s1,s2): return (1/mp.mpf(s1),1/mp.mpf(s2),mp.mpf(1))   # R=1 ; s_a=alpha_3^2/alpha_a^2 (eq:par)
def S(s1,s2): return Sigma(A_of_s(s1,s2))
def x2(A):
    """x_a = (flux strength on root plane a in the 2-form *G)^2 solving R_aa = sum/3 - x_a/2, Ricci from eq:eoms"""
    a,b,c=A; p=a*b*c
    r=[(a*a-b*b-c*c+6*b*c)/p,(b*b-a*a-c*c+6*a*c)/p,(c*c-a*a-b*b+6*a*b)/p]
    T=2*sum(r)       # sum r = T - T/2
    return [2*(T/3-ri) for ri in r], r
if __name__=="__main__":
    for s in [(2,2),(4,4)]: print(s, S(*s), [mp.nstr(v,10) for v in x2(A_of_s(*s))[0]])
    # roots on s1=s2 and scan of the fundamental region s1>=s2>=1
    import itertools
    f=lambda s1,s2: float(S(s1,s2))
    print('s1=s2 roots:'); g=np.linspace(.05,12,4000); v=[f(x,x) for x in g]
    for i in range(len(g)-1):
        if v[i]*v[i+1]<=0: print(mp.nstr(mp.findroot(lambda x:S(x,x),(g[i],g[i+1]),solver='anderson',tol=1e-50),20))
    for s2 in [1.0001,1.2,1.5,2,2.5,3,3.5,4,5,6,6.3,6.6,7]:
        g=np.linspace(s2,40,4000); v=[f(x,s2) for x in g]
        print(s2,[round(g[i],3) for i in range(len(g)-1) if v[i]*v[i+1]<=0])
    for p in [(2.87736,6.65331),(3.55091,6.34568)]:
        r=mp.findroot(lambda y:S(p[0],y),p[1]); print(p, mp.nstr(r,25), mp.nstr(S(*p),5))
