# phases of (4.9) restricted to lambda-lambda, theta-theta, theta-lambda using PRINTED C4,C6,gamma5 (both index-lowering options)
from fact import *
g=[np.block([[np.zeros((2,2)),s],[sb,np.zeros((2,2))]]) for s,sb in zip(sig,sigb)]
g5=g[0]@g[1]@g[2]@g[3]; print('g0g1g2g3 diag',np.diag(g5).real)
G6=[np.block([[np.zeros((4,4)),S[a]],[Sb[a],np.zeros((4,4))]]) for a in range(6)]
eu=np.array([[0,1],[-1,0]]);ed=-eu
C4=np.block([[-eu,np.zeros((2,2))],[np.zeros((2,2)),-ed]]); C6=np.block([[np.zeros((4,4)),-1j*np.eye(4)],[-1j*np.eye(4),np.zeros((4,4))]])
C10=np.kron(C4,C6)
for s5 in(1,-1):
  G5=np.diag([1,1,-1,-1])*s5
  Ga=[np.kron(x,np.eye(8)) for x in g]+[np.kron(G5,x) for x in G6]
  for nm,f in(('C.Gamma',lambda M:C10@M),('Gamma.C^-1',lambda M:M@np.linalg.inv(C10))):
    # block: spinor components lambda carries (dotted) x one SU4 chirality, theta (undotted) x the other
    for su in(0,1):
      ll=np.array([ [[ [f(M)[(2+x)*8+4*su+A,(2+y)*8+4*su+B] for B in range(4)] for y in range(2)] for A in range(4)] for M in Ga for x in range(2)]).reshape(10,2,4,2,4)
      tt=np.array([ [[ [f(M)[x*8+4*(1-su)+A,y*8+4*(1-su)+B] for B in range(4)] for y in range(2)] for A in range(4)] for M in Ga for x in range(2)]).reshape(10,2,4,2,4)
      lt=np.array([ [[ [f(M)[(2+x)*8+4*su+A,y*8+4*(1-su)+B] for B in range(4)] for y in range(2)] for A in range(4)] for M in Ga for x in range(2)]).reshape(10,2,4,2,4)
      def coef(X,refs):
        for n,r in refs.items():
          i=np.argmax(abs(r)); q=X.ravel()[i]/r.ravel()[i]
          if np.allclose(X,q*r) and abs(q)>1e-9: return n,np.round(q,3)
        return None
      rf={'eps.Sb':np.einsum('xy,aAB->axAyB',ehat,Sb),'eps.S':np.einsum('xy,aAB->axAyB',ehat,S)}
      print('g5sign',s5,nm,'su4 chir',su,'ll',coef(ll[4:],rf),'tt',coef(tt[4:],rf),'lt mu=0 entry phases',set(np.round(lt[0].ravel()[abs(lt[0].ravel())>1e-9],3)))
