import numpy as np, cmath
pi=np.pi; om0=-2j*pi/(3*(cmath.log(2-3**.5)+1j*pi/3))
# su(N) with 3(A+Abar)+6(f+fbar), built vectorised via the tail series; r even part only since each comes with its conjugate
def F(N,om):
  D=2/3*(om+.5);q=np.exp(-2j*pi/om);y=np.exp(-2j*pi*D/om);l=np.arange(1,120)
  c=(y**l-(q/y)**l)/(1-q**l); r=lambda t:-2j*pi/om*2*(np.cos(2*pi*np.multiply.outer(t,l))@c)
  x=(N+1-2*np.arange(1,N+1))/(2*N);M=3*r(np.add.outer(x,x));np.fill_diagonal(M,0);M=M+np.diag(M.sum(1)+6*r(x))
  P=np.eye(N)-1/N;return np.eye(N)+P@(-om/(2j*pi*N)*M)@P,P
for d in(0,.01,.05):
  print(d,[(N,'%.4g'%np.abs(np.linalg.inv(G)@P).sum(1).max()) for N in(48,96,192,384,768,1536) for G,P in[F(N,om0+d)]])
