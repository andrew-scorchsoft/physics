from bare import *; import sys
f=sys.argv[1]; d=pickle.load(open(f,'rb')); prof=lambda R:(1+R*R)**(-d['n']/2); g=G2(d['nt'],d['y'],2,2.,d.get('al',1.5),prof=prof); r=g.newton(d['U'],d['a']); U=r[0]; p=part(g,U)
print('n',d['n'],'a',d['a'],'xi2 %.1e'%g.diag(*r)['xi2'],'particle limit of q/Delta: %.5f'%p[0],flush=True)
for De in map(float,sys.argv[2].split(',')):
    q=qmin(g,U,De); print('  De %g qmin/qW %.5f   qmin/m %.5f  (ratio-limit)*De %.4f'%(De,q/De,q/np.sqrt(De*(De-3)) if De>3 else 0,(q/De-p[0])*De),flush=True)
