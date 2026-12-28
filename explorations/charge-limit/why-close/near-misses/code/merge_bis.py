# bisect merger: along Phi0 trace first-root branch continuity: count roots at fixed Phi0 in window
from scan import *
D=float(sys.argv[1]);R=float(sys.argv[2])
for x in map(float,sys.argv[3].split(',')):
    print('x',x)
    for P0 in np.arange(*map(float,sys.argv[4].split(','))):
        rs=roots(P0,x*D,D,R,np.linspace(0.7,2.2,60)/x)
        print('  %.3f'%P0,' '.join('(qA0/D %.4f M%.3f w%.4f)'%(a*x,m,w/D) for a,m,Q,w in rs))
