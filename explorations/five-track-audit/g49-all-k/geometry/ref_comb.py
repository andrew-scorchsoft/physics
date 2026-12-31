import re,numpy as np
r=[(1.7516239765459618,.14662922581719293),(1.9242288729602743,.18742636995420722)]
for l in open('ref_k4.log'):
    m=re.search(r'N (\d+) .*mean (\S+) \+- (\S+)',l);r.append((float(m[2]),float(m[3])))
a=np.array(r);print(len(a),'equal-weight mean',a[:,0].mean(),'+-',np.sqrt((a[:,1]**2).sum())/len(a),' scatter',a[:,0].std(ddof=1)/np.sqrt(len(a)))
