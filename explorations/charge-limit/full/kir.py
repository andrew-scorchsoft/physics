from shoot import *
import sys
at=float(sys.argv[1]); D=2.; x=np.array([.5648,.5702,1.0596]) if at==2 else None
def F(x,q):
    r=shoot(x[0],x[1],x[2],q,-2.,D); return [9,9,9] if r is None else [r[0],r[1],r[2]-at]
for qq in np.arange(1.,.595,-.01):
    y,i,ok,m=fsolve(F,x,args=(2*qq,),full_output=True,xtol=1e-11)
    if ok!=1: print('fail',qq,m); break
    x=y; K=invariants(R0,init(x[0],x[1],x[2],2*qq,-2.),2*qq,D)['K']
    if abs(qq*100%5)<.01 or abs(qq*100%5)>4.99 or round(qq,2) in (.87,.86,.84,.83,.82): print('%.2f K=%.0f M0=%.4f phi0=%.4f C=%.3f'%(qq,K,x[0],x[2],16*qq*qq*(x[0]*x[1]*x[2])**2))
