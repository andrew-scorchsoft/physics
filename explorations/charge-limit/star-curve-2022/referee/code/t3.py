from btrace import *
d=pickle.load(open('../out/e045.pkl','rb'));n,X,t=d['last'];C=Cont(.45,100.,n)
print([ (r['psi0'],r.get('ds')) for r in d['rows']])
for ds in(.1,.01,.001,0):
    Z=C.step(X,t,ds,verb=True,maxit=8);print(ds,Z is not None)
    if Z is not None:
        t2=C.tangent(Z,prev=t);print((C.wt*t*t2).sum(),t2[2],t[2])
