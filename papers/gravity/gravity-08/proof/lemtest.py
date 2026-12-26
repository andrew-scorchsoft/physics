# non-interval test of Lemma C on random stars (sound speed below cap, density jumps)
from fail import *
rg=np.random.default_rng(3)
def L(y,z,k): # linear star through (y,z): integrate from z0=1e-7
    s=1/k; z0=1e-7
    def go(u0):
        ev=lambda x,u:u[2]-z; ev.terminal=True
        S=solve_ivp(lambda x,u:f_(*u,k),(0,30),[z0/3,u0*z0,z0,3*s],method='DOP853',rtol=1e-11,atol=1e-15,events=ev); return S.y[:,-1]
    u=brentq(lambda q:go(q)[1]-y,y/z*.99,min(y/z*1.05+.01,s),xtol=1e-13); return go(u)
for k,K_,d in ((3.,.5,.33),(1.,1.,.25)):
    s=1/k; D0=d*.03; worst=[9,9]; n=0
    for tr in range(25):
        u0=rg.uniform(.2,.95)*s; k1=k*(1+rg.exponential(1.)*(rg.random()<.7)); x=np.array([1e-6/3,u0*1e-6,1e-6,3/k1]); r=0; 
        tot=0
        while x[0]<.03 and tot<9 and x[1]>0:
            kk=k*(1+(rg.random()<.6)*rg.exponential(3.)); dx=rg.uniform(.1,1.2)
            S=solve_ivp(lambda t,u:f_(*u,kk),(0,dx),x,rtol=1e-10,atol=1e-14); x=S.y[:,-1]; tot+=dx
            if rg.random()<.4:
                q=rg.uniform(.6,1); g=(x[0]+x[1])/(1-2*x[0]); w=x[1]+x[2]; J=x[3]*w/(g-x[3]); wn=w*q
                if wn-x[1]>x[1]*k: x[2]=wn-x[1]; x[3]=g*J/(wn+J)
            if x[1]<=0 or x[0]>.03 or x[3]<=0: break
            if x[2]<2e-6 or x[2]>.09: continue
            try: l=L(x[1],x[2],k)
            except ValueError: continue
            D=x[0]-l[0]; Y=l[3]-x[3]; f=K_*D*(1-(D/D0)**2); worst[0]=min(worst[0],D/x[2]); worst[1]=min(worst[1],(Y-f)); n+=1
    print('k',k,'checks',n,'min D/z %.3g  min(Y-f(D)) %.3g'%tuple(worst))
