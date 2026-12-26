from models import *
def ab(M,ph,Q):
    o=shoot(M,ph,Q,dense=True,small=1e-4,rtol=1e-12);t=np.linspace(-6.5,-3.,60);y=o['S'].sol(t);b=np.exp(t)
    fit=lambda v:np.polynomial.polynomial.polyfit(b,v,6)[0]
    o['be']=fit((y[1]-y[0])/b**2);o['al']=fit((2*y[0]-y[1])/b);return o
ep=lambda o:2/3*(o['C0']-o['al']*o['be']/2)
for nm,Q in (('n2 cosh(p/r3)',0.),('n2 quartic-',0.),('n2 cosh K=e^.6p',1.),('n2 cosh K=e^-p',2.)):
    M={**MOD,**CH}[nm]
    for ph in (.5,1.,1.5):
        h=1e-3;o,p,m=[ab(M,x,Q) for x in (ph,ph+h,ph-h)];dl=np.log(p['al']/m['al'])
        r=lambda e:(e(p)-e(m))/dl-3*e(o)+2*o['C0']
        print(nm,Q,ph,'with source term: %.2e   without (brief eps=n C0/(dA)): %.2e   C0 %.4f'%(r(ep),r(lambda o:2/3*o['C0']),o['C0']))
