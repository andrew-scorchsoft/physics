import sys,numpy as np
from dp4 import Fam,dp
for n,ep,z,wall,L in [(4,.4,12,1.0,0),(4,.4,20,1.0,0),(4,.4,30,1.0,0),(4,.4,6,1.15,300),(4,.4,20,1.1,300),(4,.1,6,1.0,0),(4,.1,15,1.0,0),(4,.02,10,1.0,0),(5,.4,10,1.0,0)]:
    F=Fam(n,z,ep); d=n+1; dl=F.delta(); bald=d*F.bh**-d+d*F.Q2*F.bh**(n-1)/(2*n*(n-1))
    add=(lambda p:L*np.maximum(p-F.phh,0)**3) if L else None
    if L: # smooth extension: freeze U,K analytic continuation, add cubic barrier
        pass
    o=dp(F,-1.5,F.phh*wall,0.13,0.004,0.004,Xadd=add,pcap=80,prt=1.0)
    print('n',n,'ep',ep,'z',z,'wall',wall,'vB2 %.4g RN %.4g floor-line %.3g'%(dl/2/n,d/(2*n+(n-1)*z),d/(2*n)-(n-1)/n*z),'C0 %.5f bald %.4f'%(F.C0,bald))
    for x in o: print('    b/bh %.3f minE %.5f at %.4f (sol %.4f) DP-sol %.1e (r %.3f) E(sol) %.5f'%x)
