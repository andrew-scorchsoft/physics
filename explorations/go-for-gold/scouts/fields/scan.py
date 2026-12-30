import sys,numpy as np; from multiprocessing import Pool; from coeffs import F; import lp
def g(a): 
    c3,qm=a; return (qm,c3)+lp.dmin(F,c3,qm=qm)
if __name__=="__main__":
    qms=[float(x) for x in sys.argv[1].split(',')]; cs=np.linspace(float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))
    with Pool(4) as P:
        for r in P.imap(g,[(c,q) for q in qms for c in cs]): print("qmax %.2f c3 %.4f delta_min %.3e d5 %s"%r if r[3] is not None else r,flush=True)
