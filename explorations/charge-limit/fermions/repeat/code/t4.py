from lib import *
from scipy.optimize import brentq
def root(x,y1,guess,width=.3):
    g=lambda q:(lambda o:o[0] if o[2]==1 else np.nan)(dust(np.exp(q),x,y1,1e-11))
    # scan about guess
    qs=guess+np.linspace(-width,width,41);G=np.array([g(q) for q in qs]);best=None
    for i in range(40):
        if G[i]*G[i+1]<0:
            c=brentq(g,qs[i],qs[i+1],xtol=1e-14,rtol=1e-14)
            if best is None or abs(c-guess)<abs(best-guess):best=c
    return best
def branch(x,dy0=.02,dmin=1e-9,ymax=8):
    ro=np.log(((1+np.sqrt(4-3/x**2))/3)**2) # vacuum A0=1/x, larger root
    y=.004;q=root(x,y,ro);rows=[];dy=.004;pq=None;py=None
    while q is not None and dy>dmin and y<ymax:
        o=dust(np.exp(q),x,y,1e-11);rows.append((y,np.exp(q),o[1],o[7]))
        sl=0 if len(rows)<2 else (np.log(rows[-1][1]/rows[-2][1]))/(rows[-1][0]-rows[-2][0])
        while True:
            w=max(abs(sl)*dy*.5,1e-9)+dy*.5 if len(rows)<3 else max(abs(sl*dy)*.6,1e-10)
            qn=root(x,y+dy,q+sl*dy,w)
            if qn is not None: q=qn;y+=dy;dy=min(dy*1.4,dy0*5);break
            dy*=.5
            if dy<dmin:break
    return np.array(rows)
if __name__=='__main__':
    for x in [1.005,1.01,1.02,1.03,1.04,1.05,1.0756,1.1,1.2,1.3,1.35,1.4,1.41,1.4142,1.416,1.42,1.45]:
        r=branch(x);print(x,'first a',r[0,2].round(5),'max a %.5f min a %.5f'%(r[:,2].max(),r[:,2].min()),'end y1 %.5f R0 %.5f a %.6f n %.4f'%tuple(r[-1]),len(r),'monotone',bool((np.diff(r[:,2])>0).all()),flush=True)
