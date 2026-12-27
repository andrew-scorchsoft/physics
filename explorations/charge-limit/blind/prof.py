from deep import *
De=int(sys.argv[1]);q=float(sys.argv[2]);dm=float(sys.argv[3]); s=P(90,De,5.)
o=deep(s,q,dm,log=False,ret=True)[-1]; U=o['X'].reshape(5,-1)
print('q',q,'De',De,'a',o['a'],'de',o['delta'])
print('ln z    Phi     al-be0   be-be0  ep-be0   p    Ahat2=p^2z^2/A  dln(A/B)/dlnz')
da=s.D@(U[0]-U[1])*s.z
for i in range(0,90,4):
    z=s.z[i]; print('%7.3f %8.5f %8.3f %8.4f %8.4f %8.5f %8.5f %8.4f'%(np.log(z),U[4][i]*z**De,U[0][i]-U[1][-1],U[1][i]-U[1][-1],U[2][i]-U[1][-1],U[3][i],U[3][i]**2*z*z*np.exp(-U[0][i]),da[i]))
