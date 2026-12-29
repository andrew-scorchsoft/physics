"""Part 3. Lin-Maldacena-Zhao algebra (S=k(E-B)) asks for S''=lam^2 S+mu eps, one (lam,mu) for all probes, lam=2pi/beta.
Size of the misfit to S''=lam^2 S + mu eps over 18 probes at t=0, against N.  Usage: NMAJ=10|14|18 python3 e_run3.py"""
from e_growth import *
beta=2.
for k in('SYK4','MIX','COM4','COM4pm'):
    o=[];pn=[]
    for i in range({10:20,14:12,18:2}.get(N,2)):
        s=Sys(H_model(k,np.random.default_rng(300+i))).th(beta);R=[]
        ops=[(chi[0],-1),(chi[7],-1),(chi[1]@chi[5]@chi[9],-1),(chi[2]@chi[3]@chi[8],-1),(1j*chi[4]@chi[6],1),(1j*(s.H@chi[3]-chi[3]@s.H),-1)]
        for O,g in ops:
            for tau in(0,beta/8,beta/4):
                A=s.probe(O,tau,g);a,_,b=s.S012(A,g);R.append([a,s.eps(A),b])
        R=np.array(R);c,*_=np.linalg.lstsq(R[:,:2],R[:,2],rcond=None);r=R[:,2]-R[:,:2]@c
        q=lambda C:((R[:,2]-C@np.linalg.lstsq(C,R[:,2],rcond=None)[0])**2).mean()**.5/(R[:,2]**2).mean()**.5
        o.append([np.sign(c[0])*abs(c[0])**.5*beta/2/np.pi,c[1],((r**2).mean()/(R[:,2]**2).mean())**.5,q(R[:,:1]),q(R[:,1:2])]);pn.append(R)
    print(k,'N',N,'lam*beta/2pi, mu, misfit; misfit with size only, energy only',np.round(np.mean(o,0),2),'+-',np.round(np.std(o,0)/len(o)**.5,2),flush=True)
