import mpmath as mp, numpy as np
def gl(N):
    out=[]
    for t in np.polynomial.legendre.leggauss(N)[0]:
        x=mp.mpf(float(t))
        for _ in range(6):
            a,b=mp.mpf(1),x
            for k in range(1,N): a,b=b,((2*k+1)*x*b-k*a)/(k+1)
            dp=N*(x*b-a)/(x*x-1); x-=b/dp
        out.append(((1+x)/2,1/((1-x*x)*dp*dp)))
    return [o[0] for o in out],[o[1] for o in out]
