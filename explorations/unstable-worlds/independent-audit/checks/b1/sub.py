import pickle,numpy as np,scipy.linalg as sl
from kk import roots,fluxes,build
D=pickle.load(open('exact.pkl','rb'))
def ev(p,a,b):
    v=np.concatenate([a,1/np.array(a),b]); return sum((int(c.p)/int(c.q))*np.prod(v**np.array([int(t) for t in e])) for e,c in p.items())
def mats(a,b):
    M=np.array([[ev(x,a,b) for x in r] for r in D['M']]);K=np.array([[ev(x,a,b) for x in r] for r in D['K']]);C=np.array([[ev(x,a,b) for x in r] for k,r in D['C']])
    return M,C,K,24*24/ev(D['S'],a,b)
minus=[0,1,3,5,6,7,9,10,11,12,14,16,18,19,22,24,26]; plus=[i for i in range(28) if i not in minus]
def low(a,b,idx,n=1):
    M,C,K,L2=mats(a,b); C=C[:,idx]
    N=sl.null_space(C,rcond=1e-9); V=(K@M)[np.ix_(idx,idx)];V=N.T@V@N
    return sl.eigh((V+V.T)/2,N.T@K[np.ix_(idx,idx)]@N)[0][:n]*L2
if __name__=="__main__":
    a=roots(3.3);b=fluxes(a);M,C,K,L2=mats(a,b);M0,C0,K0=build(a,b);print(abs(M-M0).max(),abs(K-K0).max(),L2)
    p=[3,5,9];psi=[18,19]
    for m in (2,3,4,5,6,6.8644,29.1356,35,40,50,60,68):
        a=roots(m);b=fluxes(a)
        print("%7.3f"%m,[round(low(a,b,ix)[0],4) for ix in (minus,[i for i in minus if i not in p],[i for i in minus if i not in psi],[i for i in minus if i not in p+psi],plus)])
