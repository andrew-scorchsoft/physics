def loo(gs,xs,k=0.06):
    G=np.concatenate([[i]*len(g['R']) for i,g in enumerate(gs)]); y=np.concatenate([g['y'] for g in gs])/LN10
    x=np.concatenate(xs); w=np.concatenate([[1/len(g['R'])]*len(g['R']) for g in gs]); res=np.zeros(len(y))
    o=np.argsort(y)
    for i in range(len(gs)):
        m=o[G[o]!=i]
        for j in np.where(G==i)[0]:
            d=abs(x[m]-x[j]); q=np.argsort(d); h=d[q[min(len(q)-1,np.searchsorted(np.cumsum(w[m][q]),k*len(gs)))]]
            s=d<=h; c=np.cumsum(w[m][s]); res[j]=y[j]-y[m][s][np.searchsorted(c,c[-1]/2)]
    return [res[G==i] for i in range(len(gs))]
def summ(R,B=None):
    a=np.array([np.mean(abs(r)) for r in R]); return a
