"""Slaved field: E = -grad(phi) solved from Gauss's law on an open L x L lattice, no independent field variable.
H = (g2/2) sum E^2, dephasing gamma*sum_l D[E_l].  Claim: no entanglement from any product state iff
  Gamma_A Gamma_B >= J^2 + c^2   (Gamma_A=gam a.a, Gamma_B=gam b.b, c=gam a.b, J=g2 a.b), i.e. gam >= g2 cot(theta).
Method A: exact Schur kernel. Method B: generic Lindblad matrix exponential with noncommuting local H added.
Method C (sufficiency): explicit ensemble of PRODUCT Kraus operators reproducing the generator."""
import numpy as np
from scipy.linalg import expm
from common import neg
rng=np.random.default_rng(1)
def lattice(Lx,Ly):
    v={(x,y):i for i,(x,y) in enumerate((x,y) for x in range(Lx) for y in range(Ly))};links=[]
    for (x,y),i in v.items():
        if (x+1,y) in v: links.append((i,v[x+1,y]))
        if (x,y+1) in v: links.append((i,v[x,y+1]))
    D=np.zeros((len(v),len(links)))
    for l,(i,j) in enumerate(links): D[i,l]=1;D[j,l]=-1
    return v,D
v,D=lattice(8,6);Pinv=np.linalg.pinv(D)     # least-energy field with div E=rho : E=Pinv rho
def half(p,q): # half difference of field for unit charge at p or q
    r=np.zeros(len(v));r[v[p]]+=.5;r[v[q]]-=.5;return Pinv@r
s=np.array([1.,-1.])
def kern(GA,GB,c,J,t,phi):
    a,b=[x.ravel() for x in np.meshgrid(s,s,indexing='ij')]
    da=a[:,None]-a;db=b[:,None]-b
    K=np.exp(t*(-.5*GA*da**2-.5*GB*db**2-c*da*db-1j*J*(np.multiply.outer(a*b,np.ones(4))-a*b)))
    return neg(K*np.outer(phi,phi.conj()),2,2)
Z=np.diag(s);I=np.eye(2);X=np.array([[0,1.],[1,0]])
def lind(H,GA,GB,c):
    ops=[np.kron(Z,I),np.kron(I,Z)];M=np.array([[GA,c],[c,GB]]);d=4;Id=np.eye(4)
    G=-1j*(np.kron(H,Id)-np.kron(Id,H.T))
    for i in range(2):
        for j in range(2):
            A,B=ops[i],ops[j];G=G+M[i,j]*(np.kron(A,B.T)-.5*np.kron(B@A,Id)-.5*np.kron(Id,(B@A).T))
    return G
pairs=[(((1,2),(2,2)),((5,2),(6,2))),(((3,2),(3,3)),((4,2),(4,3))),(((2,1),(3,2)),((4,2),(4,3))),(((0,0),(3,5)),((4,0),(7,5))),(((2,2),(3,2)),((4,2),(5,2)))]
print("pair   J/g2    cos(theta)  gamma*/g2=|cot|   numeric threshold (kernel) | Lindblad with local fields, random product states: maxneg just below / above")
g2=1.
for p in pairs:
    a=half(*p[0]);b=half(*p[1]);aa,bb,ab=a@a,b@b,a@b;co=ab/np.sqrt(aa*bb);cot=abs(co)/np.sqrt(1-co**2)
    best=lambda gam:max(kern(gam*aa,gam*bb,gam*ab,g2*ab,t,np.kron([np.cos(q),np.sin(q)],[np.cos(r),np.sin(r)])) for t in (1e-3,1e-2) for q in (.25*np.pi,) for r in (.25*np.pi,))
    # sharper: optimise product state only over |+>, short time; bisect on min eigenvalue sign
    lo,hi=0,50
    for _ in range(45):
        m=(lo+hi)/2
        if best(m)>1e-15*50: lo=m
        else: hi=m
    out=[]
    for f in (.9,1.1):
        gam=f*cot;mx=0
        for k in range(40):
            hA=rng.normal(size=3);hB=rng.normal(size=3)
            Y=np.array([[0,-1j],[1j,0]]);loc=lambda h:h[0]*X+h[1]*Y+h[2]*Z
            H=g2*ab*np.kron(Z,Z)+.3*(np.kron(loc(hA),I)+np.kron(I,loc(hB)))
            x=rng.normal(size=2)+1j*rng.normal(size=2);y=rng.normal(size=2)+1j*rng.normal(size=2);psi=np.kron(x/np.linalg.norm(x),y/np.linalg.norm(y))
            r=np.outer(psi,psi.conj()).ravel();G=lind(H,gam*aa,gam*bb,gam*ab)
            for t in (.02,.2,1.,3.): mx=max(mx,neg((expm(G*t)@r).reshape(4,4),2,2))
        out.append(mx)
    print(p,"%.4f %.4f %.4f | %.4f | %.1e %.1e"%(ab,co,cot,lo,*out))
# Method C: product Kraus. K=1+sqrt(dt)(al A+be B); need E|al|^2=GA,E|be|^2=GB,E al be*=c,E al be=-c-iJ
print("product-Kraus construction at threshold: residual of required moments (should be ~0)")
for _ in range(4):
    GA,J,c=rng.uniform(.5,2),rng.normal(),rng.normal();GB=(J*J+c*c)/GA
    z=-(c+1j*J)/GA          # be = z*conj(al)
    m2=np.conj(c/np.conj(z)) if 0 else c/np.conj(z)      # E al^2 needed: E al be* = conj(z) E al^2
    r=abs(m2);ph=np.exp(.5j*np.angle(m2)); assert r<=GA+1e-12
    al=np.array([1,-1,1j,-1j])*np.sqrt(GA)*ph;w=np.array([(1+r/GA)/4]*2+[(1-r/GA)/4]*2);be=z*al.conj()
    print("%.1e"%max(abs((w*abs(al)**2).sum()-GA),abs((w*abs(be)**2).sum()-GB),abs((w*al*be.conj()).sum()-c),abs((w*al*be).sum()+c+1j*J),abs((w*al).sum())))
# continuum: point-like and spheres; noise strength k (k=1 is gamma=g2, Diosi-Penrose/least-decoherence strength)
print("\nminimum total decoherence sqrt(GA GB)/J = 1/sin(theta) if the noise acts on the total field uniformly")
for p in pairs:
    a=half(*p[0]);b=half(*p[1]);co=a@b/np.sqrt(a@a*(b@b));print("  cos %.4f  factor %.4f"%(co,1/np.sqrt(1-co*co)))
# conditional entanglement when the slaved field is READ (record kept)
print("\nrecord kept: mean conditional negativity (one joint link A+B, J=0) and unconditional value")
for G in (.01,.1,.5,1,3,10):    # G = gamma*t, Gaussian record y with mean (a+b), var 1/(4*... ) giving factor exp(-G/2 (d(a+b))^2)
    a,b=[x.ravel() for x in np.meshgrid(s,s,indexing='ij')];m=a+b;sig=1/np.sqrt(4*G)
    y=np.linspace(-2-8*sig,2+8*sig,4001);dy=y[1]-y[0];tot=0;avg=np.zeros((4,4))
    for yy in y:
        psi=.5*np.exp(-(yy-m)**2/(4*sig**2))/(2*np.pi*sig**2)**.25;tot+=abs(psi[0]*psi[3]-psi[1]*psi[2])*dy;avg+=np.outer(psi,psi)*dy
    print("  gamma t=%-5g  mean conditional %.5f   unconditional %.1e"%(G,tot,neg(avg,2,2)))
