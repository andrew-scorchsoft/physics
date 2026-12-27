from mpmath import mp,ncdf,sqrt,exp,mpf
mp.dps=60
for P,w in ((.005,2),(.01,2),(.02,2),(.03,2),(.05,2),(.1,1)):
    P=mpf(P);w=mpf(w);N=w+1
    S=ncdf((w-N)/sqrt(P*N))-exp(2*w/P)*ncdf(-(w+N)/sqrt(P*N))
    # survival prob of drifted BM first passage from w to 0 (drift -1): S=Phi((w-N)/s)-e^{2w/P}Phi(-(w+N)/s)
    print('P=%.3f Nshelf=%g lambda1~%.0f beta=%.1e'%(P,w,1/(2*P),S))
