import numpy as np,glob,re,sys
def z(q,K): c=np.polyfit(q,1/K,1);return -c[1]/c[0]
pub={8.5:(.9500,.9550),9.0:(.9800,.9777),9.5:(.9925,.9910),9.8:(.9952,.9945),10.0:(.9950,.9950)}
pat=sys.argv[1:] 
for f in pat:
    d=np.loadtxt(f,ndmin=2);d=d[np.argsort(-d[:,1])];d=d[np.unique(d[:,1].round(5),return_index=True)[1]][::-1];a=d[0,0]
    print('==',f,'a',a,'q from %.5f to %.5f'%(d[0,1],d[-1,1]),'published v2,v3',pub.get(a))
    for nm,c in(('true',3),('left',6),('left150',7)):
        o=[]
        for cap in(2000,2500,3000,4000,1e9):
            m=d[:,c]<cap;
            for n in(2,3,5,99):
                q,K=d[m,1][-n:],d[m,c][-n:]
                if len(q)>=2 and (n==99 or len(q)==n): o.append((cap,n,round(z(q,K),4)))
        by={}
        for cap,n,v in o: by.setdefault(cap,[]).append(f'{n}:{v:.4f}')
        print('  ',nm,'; '.join(f'K<{cap:g} '+' '.join(v) for cap,v in by.items()))
