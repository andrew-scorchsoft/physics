import scipy.integrate._ivp.dop853_coefficients as c, numpy as np
n=c.N_STAGES
def a(nm,x): 
    x=np.asarray(x); d=''.join('[%d]'%k for k in x.shape)
    def f(x): return '{'+','.join(f(y) for y in x)+'}' if np.ndim(x) else '%.17gL'%x
    return 'static const double %s%s=%s;\n'%(nm,d,f(x).replace('gL',''))
open('coef.h','w').write((a('A8',c.A[:n,:n])+a('B8',c.B)+a('E3',c.E3)+a('E5',c.E5)).replace('L,',',').replace('L}','}')+'#define NS %d\n'%n)
