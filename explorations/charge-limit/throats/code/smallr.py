from full import *;from dust import r_dust
from scipy.optimize import minimize_scalar
z=goto(start(8.),8.,8.,1.0);s=grid(8.,.978,.231,'f');z=s.solve(z.interp(s),z.q,0.,'nu',0.,maxit=25)
def scan(S,De,p1,n):   # march phi0
    for p in np.geomspace(S.u[3][0],p1,n)[1:]:
        s=grid(De,S.u[0][-1],p,'f');u=S.interp(s);k=s.solve(u,S.q,S.nu,'phi0',p,maxit=20)
        if k is None: return S
        S=k
    return S
z=scan(z,8.,.60,60);De=8.
c=.60*np.sqrt(8.);print(z.info()['x'])
for d in 8*2**(np.arange(1,21)/4.):
    s=grid(d,z.u[0][-1]*np.sqrt(De/d),c/np.sqrt(d),'f')
    # rescale lengths: lambda ->lambda*sqrt(De/d)
    l=s.a*(np.exp(s.t)-1)*np.sqrt(d/De);o=Sol.__new__(Sol);o.a=s.a*1.;o.t=s.t;o.N=s.N
    class G: pass
    g=G();g.a=1.;g.t=np.log1p(l);g.N=s.N;v=z.interp(g);v[1]*=(1+l)**2;v[2]*=(1+l)
    w=1+(np.exp(s.t)-1);u=v.copy();u[0]*=np.sqrt(De/d);u[1]=v[1]/w**2;u[2]=v[2]/w;u[3]*=np.sqrt(De/d)
    x=1+(z.q/De-1)*De/d
    k=s.solve(u,x*d,z.nu,'phi0',c/np.sqrt(d),maxit=25)
    if k is None: print('fail',d);break
    z,De=k,d
    if int(round(4*np.log2(d/8)))%4==0:
        # fold
        P=[z.u[3][0]];Z=[z]
        while len(P)<40:
            k=solve_at(Z[-1],'f',d,'phi0',P[-1]*1.03)
            if k is None: print('lost',d,P[-1]);break
            P.append(P[-1]*1.03);Z.append(k)
            if len(Z)>2 and Z[-1].q>Z[-2].q: break
        F=fold([('f',Z[-3]),('f',Z[-2]),('f',Z[-1])],d);i=F.info()
        print('D=%g fold x_min=%.8f delta=(x-1)D=%.5f r=%.7f r sqrtD=%.5f phi0 sqrtD=%.4f nu=%.4f con=%.0e'%(d,i['x'],(i['x']-1)*d,i['r'],i['r']*np.sqrt(d),i['phi0']*np.sqrt(d),i['nu'],i['con']),flush=True)
        # down in phi0 : r at fixed x vs dust
        W=z;ps=z.u[3][0]
        for t in range(60):
            k=solve_at(W,'f',d,'phi0',ps*.96)
            if k is None: break
            ps*=.96
            for X_ in (1.0,1.02,1.1,1.2):
                if (W.q/d-X_)*(k.q/d-X_)<0:
                    y=solve_at(k,'f',d,'q',X_*d)
                    if y: print('   D=%g x=%.2f r=%.7f phi0=%.6f nu=%.4f dust r=%.7f'%(d,X_,y.u[0][-1],y.u[3][0],y.nu,r_dust(X_)[0] if X_>1 else 0),flush=True)
            W=k
