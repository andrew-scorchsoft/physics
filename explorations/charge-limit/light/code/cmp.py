import re,numpy as np
def rd(f):
    L=[l for l in open(f) if re.match(r'\s*\d+ a ',l)]; D={}
    for l in L: t=l.split(); D[float(t[2])]=(float(t[4]),float(t[12] if t[11]=='Kmax' else t[11]))
    a=np.array(sorted((v[0],k) for k,v in D.items())); return a
from scipy.interpolate import CubicSpline as CS
F={f:rd(f+'.log') for f in ('r8','r8b','v8lo','v8hi')}
for p in (.43,.44,.45,.458):
    o=[]
    for f,A in F.items():
        if A[0,0]<=p<=A[-1,0]:
            A=A[np.concatenate(([True],np.diff(A[:,0])>1e-3))]; o.append('%s %.6f'%(f,CS(A[:,0],A[:,1])(p)))
    print(p,o)
A=F['r8b']; k=(A[:,0]>.43); c=np.polyfit(A[k,0]-.466,A[k,1],3); x=np.linspace(-.02,.02,4001); v=np.polyval(c,x); print('r8b fold',v.max(),.466+x[v.argmax()])
