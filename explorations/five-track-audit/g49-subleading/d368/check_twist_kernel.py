import mpmath as m,itertools
m.mp.dps=55
def intervals(z):return list(zip(range(0,len(z),2),range(1,len(z),2)))
def mom(z,ij,fun):
    i,j=ij;a,b=z[i],z[j]
    def f(th):
        u=(a+b)/2+(b-a)/2*m.cos(th)
        return fun(u)/m.sqrt(m.fprod(abs(u-v) for k,v in enumerate(z) if k not in ij))
    return m.quad(f,[0,m.pi/2,m.pi]) # half-period up to phase
def p(z,u,par):return m.fprod(u-z[i] for i in range(par,len(z),2))
def bj(z,j,u):return (p(z,u,0)*p(z,z[j],1)+p(z,u,1)*p(z,z[j],0))/(2*(u-z[j])**2)
def matrix(z,ints):
    return m.matrix([[mom(z,ij,lambda u,k=k:u**k) for k in range(len(z)//2-1)] for ij in ints])
def corr(z,j):
    cut=[ij for ij in intervals(z) if j not in ij]
    A=matrix(z,cut)
    b=m.matrix([mom(z,ij,lambda u:bj(z,j,u)) for ij in cut])
    c=m.lu_solve(A,b)
    return {(i,j):bj(z,j,z[i])-sum(c[k]*z[i]**k for k in range(len(c))) for i in range(len(z)) if i!=j}
def g(z):
    n=len(z)//2
    if n==1:return abs(z[1]-z[0])**(-m.mpf(1)/8)
    A=2*matrix(z,intervals(z)[:-1])
    return (2*m.pi)**(m.mpf(n-1)/2)/m.sqrt(abs(m.det(A)))*m.fprod(abs(u-v)**(-m.mpf(1)/8) for u,v in itertools.combinations(z,2))
z=list(map(m.mpf,[0,1,2,3,4,5]))
E={}
for j in range(6): E.update(corr(z,j))
print('G6',g(z))
print('sym err',max(abs(E[i,j]-E[j,i]) for i in range(6) for j in range(i)))
for i,j in [(0,2),(0,4),(0,1),(4,5),(1,3),(2,5)]: print(i,j,'reduced=',m.nstr(E[i,j],18))
for eps in [m.mpf('0.01'),m.mpf('0.001'),m.mpf('1e-5')]:
    z2=[0,eps,2,3,4,5]
    ratio=g(z2)*eps**(m.mpf(1)/8)/g(z2[2:])
    print('ope',eps,m.nstr(ratio,18))
    assert abs(ratio-1)<eps**2
z4=list(map(m.mpf,[0,1,3,5]))
eta=(z4[1]-z4[0])*(z4[3]-z4[2])/((z4[2]-z4[0])*(z4[3]-z4[1]))
pref=((z4[2]-z4[0])*(z4[3]-z4[1])/((z4[1]-z4[0])*(z4[3]-z4[0])*(z4[2]-z4[1])*(z4[3]-z4[2])))**(m.mpf(1)/8)
ref=pref*m.sqrt(m.pi/(2*m.ellipk(eta)))
print('4 point ratio',g(z4)/ref)
eps=lambda a,b: (1 if (a,b)==(0,1) else -1 if (a,b)==(1,0) else 0)
terms=[]
for pair in [(0,1,2,3),(0,3,1,2)]:
    i,j,k,l=pair
    spin=0
    x14=(z[0]-z[3])*(z[1]-z[2]);x12=(z[0]-z[1])*(z[2]-z[3])
    for a,b,c,d in itertools.product(range(2),repeat=4):
        s=(a,b,c,d);spin+=eps(s[i],s[j])*eps(s[k],s[l])*(eps(a,b)*eps(c,d)*x14-eps(a,d)*eps(b,c)*x12)
    dot=eps(i%2,j%2)*eps(k%2,l%2)
    terms.append(dot*spin*E[i,j]*E[k,l])
    print(pair,'spin',spin,'dot',dot, 'reduced Eproduct',m.nstr(E[i,j]*E[k,l],20),'term',m.nstr(terms[-1],20))
print('sum', m.nstr(sum(terms),20))
# stripped all matter magnitude (j normalizations not fixed, gamma contraction magnitude 2 each)
vprod=m.fprod(abs(z[i]-z[j]) for i,j in itertools.combinations(range(4),2))
pprime=m.fprod(m.sqrt(abs(m.fprod(z[i]-z[k] for k in range(6) if k!=i))) for i in range(4))
res=g(z)**4*4*sum(terms)/(m.sqrt(vprod)*pprime*m.sqrt(z[5]-z[4]))
print('matter magnitude',m.nstr(abs(res),20))
print('raised ghost bc, superghost',(-z[4]+z[0])*(z[0]-z[5])*(z[4]-z[5]),1/(z[5]-z[4]))
import numpy as np
from scipy.special import roots_chebyt
x,w=roots_chebyt(128)
def pm(z,ij,f):
    i,j=ij;u=(float(z[i])+float(z[j]))/2+(float(z[j])-float(z[i]))/2*x
    den=np.sqrt(np.prod([abs(u-float(v)) for k,v in enumerate(z) if k not in ij],axis=0))
    return np.sum(w*f(u)/den)
zz=np.array(list(map(float,z)))
def bp(j,u):
    a=np.prod([u-zz[i] for i in range(0,6,2)],axis=0); b=np.prod([u-zz[i] for i in range(1,6,2)],axis=0)
    A=np.prod([zz[j]-zz[i] for i in range(0,6,2)]);B=np.prod([zz[j]-zz[i] for i in range(1,6,2)])
    return (a*B+b*A)/(2*(u-zz[j])**2)
E2={}
for j in range(6):
    cuts=[ij for ij in intervals(z) if j not in ij]
    A=np.array([[pm(z,ij,lambda u:u**k) for k in (0,1)] for ij in cuts]); b=np.array([pm(z,ij,lambda u:bp(j,u)) for ij in cuts]); c=np.linalg.solve(A,b)
    for i in range(6):
        if i!=j:E2[i,j]=bp(j,zz[i])-c[0]-c[1]*zz[i]
A2=2*np.array([[pm(z,ij,lambda u:u**k) for k in (0,1)] for ij in intervals(z)[:-1]])
g2=2*np.pi/np.sqrt(abs(np.linalg.det(A2)))*np.prod([abs(u-v)**(-1/8) for u,v in itertools.combinations(zz,2)])
print("indep relative G6",abs(g2/float(g(z))-1),"E max abs err",max(abs(E2[k]-float(E[k])) for k in E))
s2=14*E2[0,1]*E2[2,3]+10*E2[0,3]*E2[1,2]
print("indep spin sum ratio",s2/float(sum(terms)))
assert abs(g(z)-m.mpf('1.001336285147149721625561923202392737034389620865322623')) < m.mpf('1e-49')
assert max(abs(E[i,j]-E[j,i]) for i in range(6) for j in range(i)) < m.mpf('1e-48')
assert abs(g(z4)/ref-1) < m.mpf('1e-48')
assert abs(g(z2)*m.mpf('1e-5')**(m.mpf(1)/8)/g(z2[2:])-1) < m.mpf('1e-10')
assert sum(terms)>2000 and abs(res)>4
assert abs(g2/float(g(z))-1) < 1e-13
assert max(abs(E2[k]-float(E[k])) for k in E) < 1e-11
assert abs(s2/float(sum(terms))-1)<1e-12
