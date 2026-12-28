# gfun.py file : functional derivative of the fold charge with respect to R*mu(R), per unit ln R
import light; from search import *
b=start(sys.argv[1],'gf'); assert refold(b); g=b.g; out(b,'g')
X=linm(b,[np.eye(g.ny)[i] for i in range(1,g.ny-1)]); T=b.tan[0]; den=ip(T,X[1]); G=np.array([-ip(T,x)/den for x in X[2:]])/SQ
s=np.log(g.R[1:-1]); w=np.gradient(s); m=g.mu[1:-1]; K=G/w
for i in range(0,len(s),3): print('R %.4g  R*mu %.4f  dq/d(R mu)/dlnR %.5f  '%(np.exp(s[i]),m[i],K[i]))
print('a dq/da',G@m,'dilatation',G@np.gradient(m,s)); np.savez(sys.argv[2],s=s,G=G,w=w,m=m)
