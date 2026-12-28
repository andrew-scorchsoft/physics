from ends3 import *
def go(q,f,row,Ts):
    a=load(f)[row]; 
    for T in Ts:
        v=np.array([np.log(a[0]),np.log(a[1]),max(rM(a[2]),guess_min(q)*1.0005)]); f0=res(v,q,T,1); print(q,'start M %.5f'%a[2],'T',T,f0); f=f0
        for it in range(10):
            J=np.zeros((3,3))
            for j in range(3):
                d=np.zeros(3);d[j]=3e-6*np.exp(-1.3*T);J[:,j]=(res(v+d,q,T)-res(v-d,q,T))/(2*d[j])
            st=np.linalg.solve(J,-f[:3]); l=1
            while True:
                f1=res(v+l*st,q,T,1)
                if f1 is not None and (np.linalg.norm(f1[:3])<np.linalg.norm(f[:3])): break
                l/=2
                if l<1e-3: break
            if l<1e-3: break
            v=v+l*st; f=f1
            if np.linalg.norm(f[:3])<1e-10: break
        print('   it',it,'f',f,'rs %.7f M %.6f s0 %.8f w %.8f'%(v[2],10*(v[2]+2*v[2]**3),*np.exp(v[:2])))
if __name__=='__main__':
    go(.6,'../out/main_0.60.txt',-1,(8,9,10,11))
    go(.62,'../out/main_0.62.txt',-1,(8,9,10,11))
    go(.584,'../out/reddn_0.584.txt',-1,(7,8,9))
