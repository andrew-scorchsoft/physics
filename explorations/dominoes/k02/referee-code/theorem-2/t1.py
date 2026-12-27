from m import *
def Y(D,om,eta):
    b=np.imag(D)/om.imag; a=np.real(D)-b*om.real; y=np.exp(-2j*pi*(D-np.floor(a))/om); q=np.exp(-2j*pi/om); return y if eta<0 else q/y
# tail-series check of R'
om=0.9*np.exp(.4j*pi); D=.62*(om+.5)
l=np.arange(1,60);q=np.exp(-2j*pi/om);y=np.exp(-2j*pi*D/om);t=.23
print('R prime',Rp(np.array([om*t+D]),om)[0], (-2j*pi/om*((y*np.exp(-2j*pi*t))**l-(q/y*np.exp(2j*pi*t))**l)/(1-q**l)).sum())
print('== SYM')
for eps,th in((.9,.4),(2.2,.3)):
  om=eps*np.exp(1j*pi*th)
  for eta in(-1,1):
    r=[.62,.65,.73];xi=[.021+.013j,-.017+.019j,-.004-.032j];De=[a*(om-eta/2)+b for a,b in zip(r,xi)]
    Ys=[Y(d,om,eta) for d in De];q=np.exp(-2j*pi/om);print(eps,eta,'prodY/q-1',abs(np.prod(Ys)/q-1))
    lim=[np.prod([1-v**l for v in Ys])/(1-q**l) for l in(1,2,3)]
    for T in'ABCD':
      o=[]
      for N in(8,16,32):
        nd=[(T,N)];w=wts(nd,'adj',0);F,P=Fprime(nd,[(w,d) for d in De],om,eta);ev=np.linalg.eigvals(F);o.append((inv(F,P),max(abs(ev-x).min() for x in lim)))
      print(' ',T,*('%.4f/%.1e'%z for z in o))
print('== counterexample')
import cmath
Ys=3**.5-2
for k in(0,1,-1):
  om=-2j*pi/(3*(cmath.log(-Ys)+1j*pi+4j*pi/3+2j*pi*(k-1)))
  if om.imag<=0: continue
  D=2/3*(om+.5);y=Y(D,om,-1);print('k',k,'om',om,'Y',y,'det S1',1-(3*y/(1+y+y*y))**2,'growth Re log I /N^2',(-4j*pi*.5/27*(2*om+1)**3/om**2).real)
  for d in(0,.01):
    o=[]
    for N in(4,8,12,16,24):
      nd=[('A',N)]*2;F,P=Fprime(nd,[(wts(nd,'bif',0,1),2/3*(om+d+.5))]*3+[(wts(nd,'bif',1,0),2/3*(om+d+.5))]*3,om+d,-1);s,ld=np.linalg.slogdet(F);o.append('N=%d inv %.3g logdetF %.2f'%(N,inv(F,P),ld))
    print('  shift',d,o)
