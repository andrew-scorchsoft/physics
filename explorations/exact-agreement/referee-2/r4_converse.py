"""4b: speed zero (or 1) while the family's tilt limit is g, as small as we like.
Loop of pulses with spacing g: E, O, O^-1, E^-1 (E/O = even/odd bond rotations), repeated; optionally one swap layer per unit clock."""
import numpy as np
rng=np.random.default_rng(5);N=26
R=lambda a:np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
def schedule(g,tmax,slow):
    ev=[];n=0;t=g
    while t<tmax:
        for par,ang in ((0,.7),(1,.9),(1,-.9),(0,-.7)): ev.append((t,par,ang)); t+=g
        if slow and t>=n+1: ev.append((t,n%2,np.pi/2)); t+=g; n+=1
    return ev
def adv(U,T,x,new,ev):
    if x<N-1:
        for t,par,a in ev:
            if T[x]<t<=new and x%2==par: U[[x,x+1]]=R(a)@U[[x,x+1]]
    T[x]=new
def final(ev,tilt,end):
    U=np.eye(N);T=np.zeros(N)
    while (T<end-1e-12).any():
        x=rng.integers(N);lim=min([end]+[T[y]+tilt for y in (x-1,x+1) if 0<=y<N])
        if lim>T[x]: adv(U,T,x,T[x]+(lim-T[x])*rng.uniform(.4,1) if lim-T[x]>1e-2*tilt else lim,ev)
    return U
def reach(U): i,j=np.nonzero(abs(U)>1e-9); return abs(i-j).max()
for g in (.2,.1,.05):
    for slow in (0,1):
        end=4.0+g/2; ev=[e for e in schedule(g,end,slow)]
        rs=[]; U=np.eye(N)
        for t,par,a in ev:
            for x in range(par,N-1,2): U[[x,x+1]]=R(a)@U[[x,x+1]]
            rs.append((round(t,2),reach(U)))
        ok=[final(ev,.99*g,end) for _ in range(3)];bad=[final(ev,3.5*g,end) for _ in range(3)]
        print(f"g={g} slow={slow}: reach over whole run max {max(r for _,r in rs)}, at end {rs[-1][1]} after clock 4; path spread tilt .99g {max(abs(a-ok[0]).max() for a in ok):.1e}, tilt 3.5g {max(abs(a-bad[0]).max() for a in bad):.1e}")
