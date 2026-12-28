from th import *
P,u,a,q2,z=load(sys.argv[1]); st=float(sys.argv[2]); tg=P.smooth(u); d=tg-P.refu; i,j,f=np.unravel_index(np.abs(d).argmax(),d.shape); print('lag %.3f at R=%.5f(%d) f%d'%(np.abs(d).max(),P.R[i],i,f)); 
for i in range(0,P.nR,12): print('%.5f'%P.R[i],d[i,0,:2].round(3),end=' ')
print(); P.setref(P.refu+st*d,direct=True); r=sol(P,u,a,q2,LU(),10,True); print(r[3],r[1])
