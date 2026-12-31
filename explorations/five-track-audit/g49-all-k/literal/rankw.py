from pencil import *
a=np.zeros((4,3)); a[3,2]=2; ch=np.zeros((6,4)); ch[0,2]=ch[0,3]=1; w=np.zeros((2,2))
r=lambda **c: np.linalg.matrix_rank(pencil(a,ch,w,c=c,C=1.0),tol=1e-9)
print('typeset, eps raising read by left contraction: rank',r()); print('corrected mm=i:',r(mm=1j)); print('ll->-ll (other raising / kappa=1 reading):',r(ll=-1)); print('kappa=i equivalent (ta*i, ll*-1):',r(ll=-1,ta=1j))
