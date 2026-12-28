import numpy as np
L=[l.split() for l in open('KQ10.out') if l.startswith('KQ')]; q=np.array([float(l[1]) for l in L]); K=np.array([float(l[2]) for l in L]); u=1/K
print('fold 0.98182'); 
for i in range(len(q)-1): p=np.polyfit(u[i:i+2],q[i:i+2],1); print('two points q %.4f %.4f  K %.0f to %.0f -> q at 1/K=0: %.4f'%(q[i],q[i+1],K[i],K[i+1],p[1]))
for lo,hi in ((600,1000),(600,1700),(600,2600),(900,2600),(1600,4100),(2500,5100),(4000,1e4),(1e4,3e4),(600,3e4)):
    m=(K>=lo)&(K<=hi); s=np.polyfit(q[m],u[m],1); print('least squares K %g to %g, %d points, q %.4f..%.4f -> %.4f'%(lo,hi,m.sum(),q[m].min(),q[m].max(),-s[1]/s[0]))
