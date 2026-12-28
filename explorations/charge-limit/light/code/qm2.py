from bare import *; import sys,time
f=sys.argv[1]; d=pickle.load(open(f,'rb')); n=d['n']; prof=lambda R:(1+R*R)**(-n/2); g=G2(d['nt'],d['y'],2,2.,d.get('al',1.5),prof=prof); U=d['U']; p=part(g,U)
print('n',n,'a',d['a'],'particle limit of q/Delta: %.5f'%p[0],'at R %.2f'%p[1],flush=True)
for De in map(float,sys.argv[2].split(',')):
    q=qmin(g,U,De); print('  De %g qmin/qW %.5f   qmin/m %s  (ratio-limit)*De %.4f'%(De,q/De,'%.5f'%(q/np.sqrt(De*(De-3))) if De>3 else '-',(q/De-p[0])*De),flush=True)
