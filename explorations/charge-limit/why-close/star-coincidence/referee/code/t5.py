from saddle import *
def slope(d,De,e,p=.02):
    r=[]
    for pp in(p,p/2):
        s=Star(d,De,60);w=De;u=s.guess(pp,e);
        # small amplitude: solve at fixed e by secant on w using dense newton
        u,T=s.solve(u,pp,w);u,T,w=at_e(s,u,pp,w,e);o=s.obs(u);r.append((o['emu']-De)/o['q'])
    return (4*r[1]-r[0])/3
for d,De in ((4,3.),(4,4.),(4,6.),(4,10.),(3,2.),(3,3.),(3,4.),(3,10.)):
    b=Star(d,De,8).bal();a=[slope(d,De,b*x) for x in(.9,1.,1.1)]
    lo,hi=.4,1.2
    X=np.array([.9,1,1.1])**2;c=np.polyfit(X,np.array(a)*np.array([.9,1.,1.1]),1)  # e*slope linear in e^2
    z=-c[1]/c[0]
    print(d+1,De,"d(e mu)/dq at balance: %.6f ; zero at e2/bal2=%.6f e2=%.5f ratio e=%.6f; fit resid %.1e"%(a[1],z,z*b*b,np.sqrt(z),np.polyval(c,1.)-a[1]),flush=True)
