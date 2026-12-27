import numpy as np
L=np.load('dig_L.npy'); R=np.load('dig_R.npy'); n=min(len(R),len(L)); 
ox=np.mean([(R[i,0]-604-5*(L[i,0]-31))/4 for i in range(n)]); oy=np.mean([((R[i,1]-46)-6.25*(L[i,1]-46))/5.25 for i in range(n)]); sc=[(R[i,0]-604-5*(L[i,0]-31))/4 for i in range(n)]
x=1+(L[:,0]-31+ox)/446; S=(L[:,1]-46+oy)/89.2; print('offset',ox,oy,'scatter',np.std(sc)); np.savez('S_pub.npz',x=x,S=S); r=np.sqrt(S/np.pi)
for ast in (6.99,): print([(a,round(float(np.interp(a/ast,x,r)),4)) for a in (7.12,7.25615,7.359,7.6384,8.0,8.2,9.0527)]); print('first',x[0]*ast,r[0])
