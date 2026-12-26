# (i) alternate quantisation (Delta=s=1, n=2, d-2s=1): source=coefficient of b^2.  (ii) first law with source term
from models import *
def ab(M,ph,Q):
    o=shoot(M,ph,Q,dense=True,small=1e-4,rtol=1e-12)
    if o is None:return None
    t=np.linspace(-6.5,-3.,60);y=o['S'].sol(t);b=np.exp(t)
    fit=lambda v,k:np.polynomial.polynomial.polyfit(b,v,6)[0]
    o['be']=fit((y[1]-y[0])/b**2,0);o['al']=fit((2*y[0]-y[1])/b,0)
    o['dbe']=fit((y[6]-y[5])/b**2,0);o['dal']=fit((2*y[5]-y[6])/b,0);return o
if __name__=='__main__':
  pass
tot=viol=uns=unsv=0;fl=0;worst=9;ex=[]
for nm in ['n2 cosh(p/r3)','n2 cosh K=e^.6p','n2 cosh K=e^-p','n2 g1.4 D2','n2 g1.4 K=e^-1.4p']:
    M={**MOD,**CH}[nm]
    for Q in ([0.] if M['K'] is one else [.5,1.,2.]):
        for ph in np.linspace(.3,6,16):
            h=1e-3;o,p,m=ab(M,ph,Q),ab(M,ph+h,Q),ab(M,ph-h,Q)
            if None in (o,p,m) or o['al']*p['al']<0:continue
            ep=lambda o:2/3*(o['C0']-o['al']*o['be']/2)
            # first law at fixed leading coefficient (standard quantisation)
            dl=np.log(p['al']/m['al']);fl=max(fl,abs((ep(p)-ep(m))/dl-3*ep(o)+2*o['C0'])/o['C0']) if o['neg']==0 and nm!='n2 g1.4 D2' and abs(dl)>1e-4 else fl
            if p['be']*m['be']<=0:continue
            cs=(1-2*np.log(p['C0']/m['C0'])/np.log(p['be']/m['be']))/2;S=(1-cs)*o['H'];U=float(bound(2,S))
            stab=o['neg']==0 and o['dal']*o['dbe']<0
            if stab:
                tot+=1;viol+=o['vB2']<U-1e-7;worst=min(worst,o['vB2']/U if U else 9)
                if tot%6==1:ex.append((nm,Q,round(ph,2),round(o['H'],3),round(cs,4),round(o['vB2'],4),round(U,4)))
            else:uns+=1;unsv+=o['vB2']<U-1e-7
print('alt quant: stable',tot,'viol',viol,'min ratio',worst,'unstable',uns,'of which violate',unsv);print(*ex,sep='\n')
print('first law residual max (rel to C0)',fl)
