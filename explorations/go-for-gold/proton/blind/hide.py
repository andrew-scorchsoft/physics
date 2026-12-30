import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def ckm(s12=.2250,s23=.0418,s13=.00373,dl=1.147):
    c12,c23,c13=[np.sqrt(1-x*x) for x in(s12,s23,s13)];e=np.exp(1j*dl)
    return np.array([[c12*c13,s12*c13,s13/e],[-s12*c23-c12*s23*s13*e,c12*c23-s12*s23*s13*e,s23*c13],[s12*s23-c12*c23*s13*e,-c12*s23-s12*c23*s13*e,c23*c13]])
V=ckm()
W=dict(pi=.159/np.sqrt(2),pip=.159,K0=.0854,us_d=-.0398,ud_s=-.109,ds_u=-.0443,eta=.006) # |RL| lattice 2111.01608 continuum; eta: ChPT size only
def amps(UC,DC,EC,U,D,E,N,k1,k2):
    H=lambda A,B:A.conj().T@B
    a,b=k1,k2 # k1^2,k2^2
    ce =a*H(UC,U)[0,0]*H(DC,E)+b*np.outer(H(DC,U)[:,0],H(UC,E)[0])      # [beta,alpha]
    cec=a*(H(UC,U)[0,0]*H(EC,D)+np.outer(H(EC,U)[:,0],H(UC,D)[0]))        # [alpha,beta]
    cn=lambda al,be:a*H(UC,D)[0,al]*H(DC,N)[be]+b*H(DC,D)[be,al]*H(UC,N)[0]
    return ce,cec,cn
def channels(M,k1,k2):
    ce,cec,cn=amps(*M,k1,k2); n=lambda v:np.sqrt(np.sum(np.abs(v)**2))
    o={}
    for i,l in enumerate(('e','mu')):
        o['p>pi0 '+l]=W['pi']*np.hypot(abs(ce[0,i]),abs(cec[i,0]))
        o['p>K0 '+l]=W['K0']*np.hypot(abs(ce[1,i]),abs(cec[i,1]))
    o['p>pi+ nu']=W['pip']*n(cn(0,0))
    o['p>K+ nu']=n(W['us_d']*cn(0,1)+W['ud_s']*cn(1,0))
    o['n>K0 nu']=n(W['ds_u']*cn(0,1)-W['ud_s']*cn(1,0))
    o['n>K0 nu ']=o.pop('n>K0 nu')
    return o
def comp(*cols):
    """complete orthonormal columns (list of (pos,vec))"""
    M=np.zeros((3,3),complex);vs=[c[1] for c in cols];Q,_=np.linalg.qr(np.array(vs+[rng.normal(size=3)+1j*rng.normal(size=3) for _ in range(3-len(vs))]).T)
    free=[i for i in range(3) if i not in [c[0] for c in cols]]
    for (p,v) in cols:M[:,p]=v
    for j,f in enumerate(free):M[:,f]=Q[:,len(vs)+j]
    return M
def hidden(k1,k2,phases=None,branch='e3=a'):
    U=np.eye(3,dtype=complex); ph=np.exp(2j*np.pi*(rng.random(5) if phases is None else phases)); D=np.diag(ph[:3])@V@np.diag([ph[3],ph[4],1])
    u,d1,d2=U[:,0],D[:,0],D[:,1]
    a=np.cross(u,d1).conj();a/=np.linalg.norm(a)
    y=a.conj()@d2
    z=-(W['ud_s']/W['us_d'])*(1+k1/k2)*y      # <d2c,d1>
    if abs(z)>1: raise ValueError('mass ratio out of range')
    up=u-d1*(d1.conj()@u);up/=np.linalg.norm(up)
    d2c=z.conj()*d1+np.sqrt(1-abs(z)**2)*np.exp(2j*np.pi*rng.random())*up
    DC=comp((0,a),(1,d2c));UC=comp((0,a));EC=comp((2,u));E=comp((2,a));N=comp((0,(lambda v:v/np.linalg.norm(v))(rng.normal(size=3)+1j*rng.normal(size=3))))
    return (UC,DC,EC,U,D,E,N),abs(y),abs(z)
if __name__=='__main__':
    np.set_printoptions(precision=4,suppress=True,linewidth=140)
    for r in (.2,1,4,20):
        M,y,z=hidden(r,1.)
        print('\nk1^2/k2^2=',r,'|<a,d2>|=%.5f |<d2c,d1>|=%.4f'%(y,z),'unitarity err',max(np.abs(m.conj().T@m-np.eye(3)).max() for m in M),'CKM err',np.abs(np.abs(M[3].conj().T@M[4])-np.abs(V)).max())
        for k,v in channels(M,r,1.).items():print('  %-9s %.3e'%(k,v/(r+1)))
    print('r_max lattice',1/(W['ud_s']/W['us_d']*y)-1,'-> MX\'/MX max',np.sqrt(1/(W['ud_s']/W['us_d']*y)-1))
    M,y,z=hidden(1.,1.,phases=np.zeros(5))
    H=lambda A,B:np.abs(A.conj().T@B)
    for n,m in (('|UC+U|',H(M[0],M[3])),('|UC+D|',H(M[0],M[4])),('|DC+D|',H(M[1],M[4])),('|DC+U|',H(M[1],M[3])),('|EC+U|',H(M[2],M[3])),('|UC+E|',H(M[0],M[5]))):print(n,'\n',m)
