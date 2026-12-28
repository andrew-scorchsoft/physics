"""Sweep over l and radial data; closed form of the V3 excess; link to the tiny-ball numbers."""
import importlib.util as _u, os as _o
_s=_u.spec_from_file_location("m",_o.path.join(_o.path.dirname(_o.path.abspath(__file__)),"blind-v4-modes.py")); _m=_u.module_from_spec(_s); _s.loader.exec_module(_m)
globals().update({k:v for k,v in vars(_m).items() if not k.startswith("__")})
bad=[0,0];cnt=0; N=6
for l in range(2,13):
  L=l*(l+1)
  for par in 'BE':
    n2=Q(L,16*(L-2)) if par=='B' else Q(1,16*L*(L-2))      # pi N^2
    for odd in (0,1):
      M4,inf,KM=analyse(l,par,odd,N,1); M3,inf3,_=analyse(l,par,odd,N,0)
      if inf: assert inf['tt']==0 and all(c==0 for c in inf['ct']) and inf['rr']==L-2 and inf3['tt']==-Q(l*(l-1),2)
      for i in range(N):
        for j in range(N):
          cnt+=1; bad[0]+= (-M4[i][j]/4!=KM[i][j])
          if not odd: ex=0
          elif par=='B': ex=n2*Q(1,2*l+2*i+2*j+3)          # (pi/R) int phi^2
          else: ex=n2*Q(4*i*j,2*l+2*i+2*j+1) if i*j else 0  # (pi/R) int X^2, X=N r(sdot'-l sdot/r)
          bad[1]+= (-M3[i][j]/4!=KM[i][j]+ex)
print('entries',cnt,'mismatch V4:',bad[0],' mismatch V3 closed form:',bad[1])
print('V4 edge coupling l=2..: time-time block 0, h-time block 0 (asserted)')
cE=Q(1,49)*Q(8,15)     # s=-(1/7)(r^4+7t^2r^2) xEx/r^2, <(nEn)^2>=2E^2/15, over pi
M,inf,KM=analyse(2,'E',0,2,1); s=sol(2,P({(4,0):Q(1)})); v1=comps(2,'E',s)[0].at_t(one-r).ir()/2
print('E: dA|V4/(pi R^6 E^2): extremal edge',M[1][1]*cE,' light-cone-cut edge',F(2,'E',s,-v1,Q(0))[1]*cE,'(tip.py 1/189)')
M3,_,_=analyse(2,'E',0,2,0); print('E: dA|V3 extremal',M3[1][1]*cE)
# constant B: hdot_nA=(sdot/r)X_A with n.curl hdot: (nBn)=(L/2)*sdot/r^2 up to sign -> sdot=r^2*(nBn)/3 for l=2
cB=Q(1,9)*Q(8,15); M,_,_=analyse(2,'B',1,1,1); M3,_,_=analyse(2,'B',1,1,0)
print('B: dA|V4/(pi R^6 B^2)',M[0][0]*cB,'(tip.py -1/105)  dA|V3',M3[0][0]*cB)
