from core import *
def mk(n,s,kind,*a):
    d=n+1; m2=-s*(d-s)
    if kind=='poly':
        c4,c6=a; return (lambda f:-n*d+m2*f*f/2+c4*f**4+c6*f**6, lambda f:m2*f+4*c4*f**3+6*c6*f**5, lambda f:m2+12*c4*f*f+30*c6*f**4)
    if kind=='cosh':  # -nd cosh(g f)+B f^2
        g,c4=a; B=(m2+n*d*g*g)/2
        return (lambda f:-n*d*np.cosh(g*f)+B*f*f+c4*f**4, lambda f:-n*d*g*np.sinh(g*f)+2*B*f+4*c4*f**3, lambda f:-n*d*g*g*np.cosh(g*f)+2*B+12*c4*f*f)
print("n s kind args ph | cs2FD ritz z1 zsqrtf  vB2-(n-1)/2n  1/n | stable")
for n,s,k,a,phs in [(2,1,'poly',(0,0),(0.3,1,2,4)),(2,1,'poly',(-.3,0),(.5,1,2,3)),(3,1,'poly',(0,0),(.3,1,2,4)),(3,1,'cosh',(.606,0),(.5,1.5,3,5)),(3,.6,'cosh',(.65,0),(1,2,3,4,5)),(3,1,'cosh',(1.1,0),(.5,1,1.5,2,2.5,3,4)),(2,.8,'cosh',(1.0,0.1),(.5,1,2,3)),(3,1,'cosh',(.7,-.08),(.5,1,1.5,2,2.5,3,4,5)),(2,1,'cosh',(1.3,0.),(.5,1,1.5,2,3))]:
    F=mk(n,s,k,*a); 
    for ph in phs:
        L={1:9.,.8:9.,.6:12.}[s]
        try:
            c,_=cs2(*F,n,s,ph,L); S=sol(*F,n,ph,L); o=obs(F[0],n,ph,S); R=ritz(*F,n,s,ph,L); st=stable(*F,n,s,ph,L)
            print(n,s,k,a,ph,"| %.6f %.6f %.6f %.6f %.6f %.4f |"%(c,R['ritz'],R['z1'],R['zs'],o['delta']/(2*n)-(n-1)/(2*n),1/n),st[2],st[0],"da=%.3g ev=%.2g"%(st[1],R['evmin']))
        except Exception as ex: print(n,s,k,a,ph,'fail',repr(ex)[:60])
