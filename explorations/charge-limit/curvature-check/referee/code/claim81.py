import pickle,numpy as np
from scipy.interpolate import CubicSpline
Y,o=pickle.load(open('./w/state/all2.pkl','rb'))
q=np.array([r[0][0] for r in o]);V=np.array([r[1] for r in o]);i=np.argsort(q);sp=CubicSpline(q[i],np.log(V[i]))
x,k=np.loadtxt('pub_v3.txt').T
for lo in(.96,.9595,.957):
    m=x>=lo-1e-5;F=np.exp(sp(np.round(x[m]*2000)/2000));R=[]
    for N in range(20,400):
        y=np.sin(np.pi*np.arange(N+1)/2/N)**2;y=y[(y>Y[0])&(y<Y[-1])];e=np.array([np.interp(y,Y,v).max() for v in F])/k[m]-1;R.append((np.sqrt((e**2).mean()),abs(e).max(),N,e))
    R.sort(key=lambda t:t[0]);c=F.max(1)/k[m]-1;print(lo,m.sum(),[(n,round(a,6),round(b,5)) for a,b,n,_ in R[:4]],'worst q',x[m][abs(R[0][3]).argmax()],'cont max',c.max(),c.min(), 'median N rms',np.median([r[0] for r in R]))
    e=R[0][3];new=[.9755,.981,.9845,.9865,.989,.992,.994,.996];print('  8 points claimant skipped:',np.round([e[np.argmin(abs(x[m]-a))]*1e4 for a in new],2),'x1e-4')
