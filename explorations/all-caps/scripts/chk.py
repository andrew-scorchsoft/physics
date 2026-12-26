from f2 import *
for s in (.01,1/3,1):
    for t in (.1,.5,.79,.95):
        R=star(t*s,s,dx=-3.5,n_=6000); a,n,K,v,y,z,q=[R[c] for c in ('a','n','K','v','y','z','q')]
        M=(z-v)*R['dz']-R['zp']/q*R['dv']; W=R['W']; ok=n>.02*s
        S=R['R']*R['da']-R['ap']*R['dm']; P=R['ap']; b=2*y+n*n
        T=2*b+2*n*n*(1-b)*K-K*K*(a*a*b-4*a*a*n*n+2*n**4)
        Rm=((a*a-n*n)*2*K+1-2*n*n)/a
        f=S/P; lhs=np.gradient(f,R['x'])*q; rhs=Rm*f+2*n*T*W/(a*P*P); c=ok&(K>0)&(K<5)&(P>0.3*n*n)
        # sandwich for X
        g=R['g'];w=R['w'];lo=g+(2*y-w*g)/(z-v); hi=g+s*(2*z-w*g/s)/(z-v)
        print('s%.2f t%.2f M<0:%s W>0:%s S>0:%s ODE rel err %.1e  sandwich %s %s'%(s,t,(M[ok]<0).all(),(W[ok]>0).all(),(S[ok]>0).all(),np.max(np.abs(lhs-rhs)[c][3:-3]/np.abs(rhs)[c][3:-3]),(R['X']>lo)[ok].all(),(R['X']<hi)[ok].all()))
s=1/3
for t in (.3,.5,.7922):
    R=star(t*s,s); i=np.argmin(abs(R['v']-.12)); print('theta/s',t,'v %.4f K %.4f a %.4f z %.4f'%(R['v'][i],R['K'][i],R['a'][i],R['z'][i]))
