# extrapolate the walk to Nmin->0 : (a) M=M*-A Nmin^p  (b) M=M*-1/(a+b L)^2, L=-ln Nmin ; compare with M_RN(rBF)
import sys,numpy as np
from scipy.optimize import least_squares
from anal import load
from ends import guess_min
import os
for f in sys.argv[1:]:
    q=float(f.split('_')[-1][:-4]); a=load(f); L=-np.log(a[:,5]); M=a[:,2]
    lo=max(L.max()-5,L.max()*.6); m=L>lo; L=L[m];M=M[m]; w=M[-1]
    A=least_squares(lambda p:(p[0]-p[1]*np.exp(-p[2]*(L-L[0]))-M)/1,[w*1.02,w*.05,.3])
    B=least_squares(lambda p:(p[0]-1/np.abs(p[1]+p[2]*(L-L[0]))**2-M)/1,[w*1.05,1/np.sqrt(w*.1),.05])
    rb=guess_min(q)/1.002; Mb=10*(rb+2*rb**3)
    C=np.polyfit(L[M<Mb],(Mb-M[M<Mb])**-.5,1) if (M<Mb).sum()>5 else [np.nan]*2
    print(os.path.basename(f),'n%d L %.1f-%.1f last M %.4f | power: M* %.4f p %.3f rms %.1e | BKT: M* %.4f rms %.1e | M_RN(rBF) %.4f'%(m.sum(),L[0],L[-1],w,A.x[0],A.x[2],np.sqrt(np.mean(A.fun**2)),B.x[0],np.sqrt(np.mean(B.fun**2)),Mb))
