from meas import *
def seq(fs): O=[meas(f) for f in fs]; O.sort(key=lambda o:o['a']); return O
import glob
C=seq(['s_V120_00%d.npz'%i for i in range(6)]+['s_W120_00%d.npz'%i for i in (1,2,3,4,5)]); N=seq(['s_N120_00%d.npz'%i for i in range(6)])
def at(O,la,k):
    x=np.log([o['a'] for o in O]); y=np.array([np.log(o['red']) if k=='red' else o[k] if not isinstance(k,tuple) else o[k[0]][k[1]] for o in O]); i=np.argsort(abs(x-la))[:4]; i.sort(); s=0
    for j in i: s+=y[j]*np.prod([(la-x[m])/(x[j]-x[m]) for m in i if m!=j])
    return np.exp(s) if k=='red' else s
ks=['red','phi0','p20','K0','Kmax','E2m','rho',('s1.0','rA'),('s1.0','eq'),('sphi','rA'),('sL','rA'),('sL','eq'),'xi2']; print(ks)
def row(nm,O,a): print('%-8s a=%.3f '%(nm,a),' '.join('%.5g'%at(O,np.log(a),k) for k in ks),flush=True)
def one(nm,o): print('%-8s a=%.3f '%(nm,o['a']),' '.join('%.5g'%(o[k] if not isinstance(k,tuple) else o[k[0]][k[1]]) for k in ks),flush=True)
for f in ('s_F120003_000.npz','s_F120005_000.npz'):
    o=meas(f); row('coarse',C,o['a']); row('middle',N,o['a']); one('fine',o)
C=seq(['s_C116_0%02d.npz'%i for i in (5,6,7,8,9,10,11,12,13,14,15,16,17,18)])
for i in ('008','012','016'):
    o=meas('s_F116%s_000.npz'%i); row('coarse',C,o['a']); one('middle',meas('s_M116%s_000.npz'%i)); one('fine',o)
