from trace import *
for x,b in [(1.3,100),(1.3,10),(1.5,100),(1.6,100),(1.6,1),(2.5,1)]:
    r=trace(x,b,dmin=1e-12)
    print(x,b,'a list',np.round(r[::max(1,len(r)//25),2],4),r[-1,2],len(r))
    o,T=shoot(np.exp(r[-1,0]),r[-1,1],x,b,1e-11,12.,True)
    y=T[:,0]
    for yy in np.linspace(.01,y[-1],24):
        k=np.searchsorted(y,yy);k=min(k,len(y)-1);t=T[k];A=t[7]/np.exp(t[1])
        print('  y%.3f R%.4g C%.4g t%.4f s%.4f c%.4f A%.4f w%.4f E2 %.4f'%(t[0],np.exp(2*t[2]),np.exp(2*t[3]),t[4],t[5],t[6],A,A*x,t[8]/np.exp(t[1])))
