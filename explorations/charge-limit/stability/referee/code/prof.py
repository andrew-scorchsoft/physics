from ev import *
np.set_printoptions(linewidth=220,precision=3,suppress=True)
b=Bg(D_+'B098bp.npz');o=Op2(b,40,20,0,eps=.06)
l,V=eigs_near(o,.6+1.3j,4);print(l);X=V[:,0].reshape(40,20,-1);X/=X[np.unravel_index(np.abs(X).argmax(),X.shape)]
i=np.unravel_index(np.abs(X).argmax(),X.shape);print(i,o.names[i[2]],'R',o.s[i[0]]);print('c',o.xi)
print('vs c re',X[i[0],:,i[2]].real);print('vs c im',X[i[0],:,i[2]].imag);print('vs R re',X[:,i[1],i[2]].real);print('R',o.s)
for j,n in enumerate(o.names): print(n,np.abs(X[i[0],:,j]))
