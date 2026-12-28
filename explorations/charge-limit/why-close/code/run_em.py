from onset import *;import sys
n=float(sys.argv[1]);gr=Grid(int(sys.argv[2]),int(sys.argv[3]));wk=Weak(gr)
mu=(lambda a:(lambda r:a*np.exp(-np.minimum(r,1e10)**2))) if n==0 else (lambda a:(lambda r:a*(1+r*r)**(-n/2)))
np.seterr(all='ignore')
Ds=[2,4,5,6,7,8,10]
def rep(a,u):
    p,h1,h2,g,z=hess(gr,u);tr=h1+2*h2;ex=3-(1-p*p)*g*g
    print('n=%g a=%.5f Pmax=%.6f z*=%.4f h_par=%.4f h_perp=%.4f trace=%.4f (identity %.4f) g=%.4f | q_on/D: '%(n,a,p,z,h1,h2,tr,ex,g)+' '.join('%g:%.5f'%(D,onset(gr,u,D,wk)/D) for D in Ds),flush=True);return p
u=start(gr);a=.5*(n+1)**1.0;da=a/2;lo=None
u,ok=solve(gr,mu(a),u);p=rep(a,u);hist=[(a,p,u)]
while p<1 and da>1e-3:
    un,ok=solve(gr,mu(a+da),hist[-1][2] if len(hist)<2 else hist[-1][2]+(hist[-1][2]-hist[-2][2])*da/(hist[-1][0]-hist[-2][0]))
    if not ok:da/=2;continue
    a+=da;u=un;p=rep(a,u);hist.append((a,p,u))
    if len(hist)>2:
        sl=(p-hist[-2][1])/(hist[-1][0]-hist[-2][0]);da=min(da*1.5,max(.5*(1-p)/sl*1.0,1e-3)) if p<.98 else (1-p)/sl*1.0+1e-5
