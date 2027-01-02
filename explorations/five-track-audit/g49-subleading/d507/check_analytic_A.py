"""Independent elementary x primitive of the complete A ray, no u quadrature."""
import numpy as np
import sympy as S
from check_double_numeric import geom,val,deriv,terms,gauss,mean_lead,one,RDT,CDT
# Exact arbitrary quadratic residue identity and primitive.
x,z,y,c0,c1,c2=S.symbols('x z y c0 c1 c2',nonzero=True)
H=c0+c1*x+c2*x*x
cz=H.subs(x,z)/(z-y)**2;cy2=H.subs(x,y)/(y-z);cy=H.diff(x).subs(x,y)/(y-z)-H.subs(x,y)/(y-z)**2
assert S.factor(H/((x-z)*(x-y)**2)-cz/(x-z)-cy/(x-y)-cy2/(x-y)**2)==0
assert S.factor(S.diff(cz*S.log(x-z)+cy*S.log(x-y)-cy2/(x-y),x)-H/((x-z)*(x-y)**2))==0
print('PASS exact arbitrary quadratic A-ray partial fraction and primitive')
def analytic(alpha,v,s,part,word,phase,vertical=False,ta=1/6):
    x0,ax,g,a,aD,p=geom(alpha,v,part,word,phase,0);x1,*_=geom(alpha,v,part,word,phase,ta)
    Z=val(g,1j*s);Y=val(g,-1j*s);F=deriv(g,1j*s).v;H=deriv(g,-1j*s).v
    av=a.v;pv=p.v;dD=aD.d/aD.v;out=0
    for zz,yy,ff,hh in [(Z,Y,F,H),(Y,Z,H,F)]:
        z=zz.v;y=yy.v
        for bb,wgt in [(zz,hh),(yy,ff)]:
            b=bb.v;db=bb.d
            def N(X):
                if vertical:return terms(av,pv,X,z,y,b,0,0,1,True)
                B=4*((pv-z)+(av-z))*(av-X)*(pv-X)+(pv-z)*(av-X)**2+(av-z)*(pv-X)**2
                return terms(av,pv,X,z,y,b,db,dD,p.d)+terms(pv,av,X,z,y,b,db,dD,a.d)-(db-b*dD)*(av-y)**2*(pv-y)**2*B/(4*y*y*(av-pv)**4)
            nz,ny=N(z),N(y);h=(z-y)/2;nyp=(N(y+h)-N(y-h))/(2*h)
            cz=nz/(z-y)**2;cy2=ny/(y-z);cy=nyp/(y-z)-ny/(y-z)**2
            X0=x0.v;X1=x1.v
            integ=cz*np.log1p((X1-X0)/(X0-z))+cy*np.log1p((X1-X0)/(X0-y))-cy2*(X0-X1)/((X1-y)*(X0-y))
            out+=1j*s*wgt*integ/(z-y)
    return -out/ta

def mean(alpha,v,s,part,word,N,vertical=False,ta=1/6):
    if part=='C':phases=list(range(4))
    elif part=='L' and word==2:phases=list(range(3))
    else:phases=np.exp(2j*np.pi*(np.arange(N)+.37)/N).astype(CDT)
    return sum(analytic(alpha,v,s,part,word,p,vertical,ta) for p in phases)/len(phases)

def spots():
    ta=RDT(1)/6;u,uw=gauss(0,ta,60);s=RDT('.12')
    dif=[]
    for word in (1,2):
        for v,part,phase,vert in [(.5,'C',0,False),(.5,'C',2,False),(.03,'L',1+0j,False),(.02,'R',np.exp(.8j),False),(.027,'L',np.exp(1.1j),True),(.027,'R',np.exp(1.8j),True)]:
            if word==2 and part=='L':phase=1
            aa=analytic(3,RDT(v),s,part,word,phase,vert,ta)
            gg=np.sum(uw*one(3,RDT(v),s,part,word,phase,vert,u=u))/ta
            dif.append(abs(aa-gg))
    assert max(dif)<1e-12
    print('PASS 12 analytic primitive vs ordinary shifted A quadrature spots, error',float(max(dif)),flush=True)

def run(n=18,N=40,seps=.005,qe=1e-5):
    alpha=3;ta=RDT(1)/6;r0=RDT(1)/36;t0=4*r0/(1+r0)**2
    s,sw=gauss(seps,ta,n);s=s[:,None];sw=sw[:,None]
    ref=[-.0063858701153583775,.002014789211346299]
    for word in (1,2):
        vals=[];lead=[]
        for part,lo,hi in [('L',qe*r0,r0),('C',t0,1-t0),('R',qe*r0,r0)]:
            vv,vw=gauss(lo,hi,n);v=vv[None,:];vw=vw[None,:]
            sign=-1 if part=='R' else 1
            vals.append(np.sum(sw*vw*mean(alpha,v,s,part,word,N,ta=ta)/s)*sign)
            lead.append(np.sum(vw*mean_lead(alpha,v,part,word,N,ta=ta))*sign)
        for part,side in [('L',1),('R',-1)]:
            vc=t0 if part=='L' else 1-t0
            vals.append(np.sum(sw*side*(mean(alpha,vc,s,'C',word,N,True,ta)-mean(alpha,r0,s,part,word,N,True,ta))/s))
            lead.append(side*(mean_lead(alpha,vc,'C',word,N,True,ta)-mean_lead(alpha,r0,part,word,N,True,ta)))
        total=sum(vals)+seps*sum(lead)
        print('Analytic full A, raw word',word,'pieces',[complex(v) for v in vals],'total',complex(total),flush=True)
        assert abs(total-1j*ref[word-1])<1e-10
if __name__=='__main__':spots();run()
