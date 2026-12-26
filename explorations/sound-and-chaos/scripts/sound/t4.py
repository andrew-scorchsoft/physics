from models import *;from ident import cs_ident
M=MOD['n3 GN .606']
for hh in (1e-3,1e-2):print(hh,row(M,4.8,0,hh)['cs2'])
for sm in (1e-3,1e-4,1e-6):
    p,m=shoot(M,4.801,small=sm),shoot(M,4.799,small=sm);o=shoot(M,4.8,small=sm)
    dJ=p['lnJ']-m['lnJ'];print(sm,(1-M['s']*np.log(p['C0']/m['C0'])/dJ)/3,'dlnJ FD',dJ/.002,'jac',o['dlnJ'],o['tend'],o['neg'],o['nze'])
for tc in (-2.,-3.,-5.,-8.,-12.):print(tc,cs_ident(M,4.8,tc=tc))
M=MOD['n3 g1.4 D3'];
for ph in (1.,2,3.):
    o=row(M,ph);print({k:v for k,v in o.items()});print(cs_ident(M,ph)['cs2'],cs_ident(M,ph)['neg'])
