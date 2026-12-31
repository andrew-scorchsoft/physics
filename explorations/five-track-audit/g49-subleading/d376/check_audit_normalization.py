"""Independent sign check for the adapted handle periods; no modular input."""
import sympy as s
x,u,v=s.symbols('x u v',real=True,positive=True)
I=s.I
# Eta=W omega, omega' = R omega. Under S2 (omega' basis)
W=s.Matrix([[1,1],[-I,I]])/s.sqrt(2)
R=s.Matrix([[1,0],[1,1]])
S2=s.Matrix([[1,-(x+I*u)/(2*I*u)],[0,1/(2*I*u)]])
D=s.simplify(S2*R*W.inv()) # eta -> adapted forms
assert D==s.Matrix([[I*x/u,I],[-I/u,0]])/s.sqrt(2)
assert s.simplify(D.det())==-1/(2*u)
# HANDLE positive real-basis Gram
M=s.diag(u,v)*s.pi*(v-u)/v
Mad=s.simplify(D*M*D.T)
assert s.simplify(Mad.det()-M.det()/(4*u**2))==0
Y=s.Matrix([[v/2+x*x/(2*u),-x/(2*u)],[-x/(2*u),1/(2*u)]])
jac=s.factor(s.Matrix([Y[0,0],Y[1,1],Y[0,1]]).jacobian([x,u,v]).det())
assert jac==-1/(8*u**3)
assert s.simplify((-2*jac)*Y.det()**-2/(4*u**2)-1/(u**3*v**2))==0
print('eta -> adapted determinant positive square; oriented Jacobian negative; positive density product positive')
# Independent labelled ribbon double-box example. The four external legs are
# fixed half-edge leaves. Keep all attachment cyclic choices fixed.
verts={'A':['Ax','Ay','Az'],'B':['Bx','By','Bz'],
       'X1':['x1b','p1','x1a'],'X2':['x2b','p2','x2a'],
       'Y3':['y3a','p3','y3b'],'Y4':['y4a','p4','y4b']}
pairs=[('Ax','x1a'),('x1b','x2a'),('x2b','Bx'),('Ay','y3a'),
       ('y3b','y4a'),('y4b','By'),('Az','Bz')]
alpha={}
for a,b in pairs:alpha[a]=b;alpha[b]=a
for p in ['p1','p2','p3','p4']:alpha[p]=p
def faces(rev):
    cyc=verts.copy()
    if rev:cyc['B']=[cyc['B'][0],cyc['B'][2],cyc['B'][1]]
    sig={d:ds[(i+1)%len(ds)] for ds in cyc.values() for i,d in enumerate(ds)}
    face={d:sig[alpha[d]] for d in alpha}
    cycles=[]
    while face:
        a=next(iter(face)); ds=[]; b=a
        while True:
            ds.append(b);b=face.pop(b)
            if b==a:break
        cycles.append(tuple(d for d in ds if d.startswith('p')))
    return cycles
h,p=faces(False),faces(True)
assert len(h)==1 and len(h[0])==4
assert len(p)==3 and sum(not d for d in p)==2
def cycword(w):return min(w[i:]+w[:i] for i in range(len(w)))
assert cycword(h[0])==cycword(next(d for d in p if d))
print('Fixed external sides: core reversal changes N^0 single trace to N^2 same trace, with opposite commutator sign',h,p)
# For all rotations, the ratio of commutator sign to the product of the four
# external local side signs depends *only* on core genus.
from itertools import product
from collections import Counter
rat=Counter()
for bits in product((0,1),repeat=6):
    cyc={k:(ds[::-1] if bit else ds) for (k,ds),bit in zip(verts.items(),bits)}
    sig={d:ds[(i+1)%len(ds)] for ds in cyc.values() for i,d in enumerate(ds)}
    f={d:sig[alpha[d]] for d in alpha}
    nc=0
    while f:
        start=next(iter(f)); d=start
        while True:
            d=f.pop(d)
            if d==start:break
        nc+=1
    assert nc in (1,3)
    col=(-1)**sum(bits); side=(-1)**sum(bits[2:])
    rat[(nc,col*side)]+=1
assert rat=={(1,1):32,(3,-1):32}
print('All 64 rotations: sign after external-side parity is genus-only',rat)
