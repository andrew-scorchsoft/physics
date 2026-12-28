import pickle,numpy as np
np.set_printoptions(precision=1,suppress=True,linewidth=170)
Y,o=pickle.load(open('../state/all2.pkl','rb'));o=[r for r in o if r[0][0]>=.9599];pub=np.array([r[0][1] for r in o]);V=np.array([r[1] for r in o])
r=V.max(1)/pub-1;print(len(o),'points q>=0.96; continuous max: min %.5f max %.5f rms %.5f'%(r.min(),r.max(),np.sqrt((r**2).mean())));R=[]
for N in range(20,320):
    y=np.sin(np.pi*np.arange(N+1)/2/N)**2;y=y[(y>Y[0])&(y<Y[-1])];e=np.array([np.interp(y,Y,v).max() for v in V])/pub-1;R.append((np.sqrt((e**2).mean()),np.abs(e).max(),N,e))
R.sort(key=lambda t:t[0]);print([('N',n,'rms %.5f max %.5f'%(a,b)) for a,b,n,_ in R[:5]]);print('typical rms',np.median([t[0] for t in R]));print(R[0][3]*1e4)
