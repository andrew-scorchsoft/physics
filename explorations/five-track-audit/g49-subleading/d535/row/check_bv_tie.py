"""Exact tie, over all 77 weight-six solutions of D502, between
  (beta+betab)/2  : the massive-source rows  gamma c c* mu Wbar  and  gamma c c* mubar W,
  fw_red          : the all-active gauge row w* c w (w wbar) after eliminating the auxiliary D,
  F_red           : the gauge row w* c F w after eliminating D (the mass-stub companion measured in D529/D530)."""
import sys,os
D502=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','d502'); sys.path.insert(0,D502)
os.chdir(D502)
src=open('check_massive_row.py').read().split('# invariant built from u')[0]
exec(src)
beta=func([('*','c'),('c',),('g',0,0),('mu',0),('wb',1)]); betab=func([('*','c'),('c',),('g',1,0),('mub',0),('w',0)])
fw=func([('*','w',0),('c',),('w',0),('w',0),('wb',1)])
dD=func([('*','w',0),('c',),('w',0),('D',0,1)]); dF=func([('*','w',0),('c',),('w',0),('F',0,1)])
# D equation of the leading action on the aligned line w=(w0,0), wbar=(0,wb1): 2 a D01 + b F01 + e w0 wb1 = 0
a=func([('D',0,1),('D',0,1)])(S0); b=func([('D',0,1),('F',0,1)])(S0); e=func([('D',0,1),('w',0),('wb',1)])(S0)
i2=inv(2*a); dDdF=(-b*i2)%P; dDdu=(-e*i2)%P
print('D01 = (%s) F01 + (%s) w0 wb1'%(rat(dDdF),rat(dDdu)))
# leading reduced action S4 = s4 u^2 and mass term F01 w0 wb1: same D-elimination
cF=(b*dDdu+e*dDdF+2*a*dDdF*dDdu)%P ; c4=(a*dDdu*dDdu+e*dDdu)%P
print('reduced action: F01 u coefficient',rat(cF),', u^2 coefficient',rat(c4))
rows=[]
for x in sols:
    fr=(fw(x)+dD(x)*dDdu)%P; Fr=(dF(x)+dD(x)*dDdF)%P
    rows.append((fr,Fr,(beta(x)+betab(x))*inv(2)%P,(beta(x)-betab(x))*inv(2)%P))
M=flint.nmod_mat(len(rows),3,P)
for i,r in enumerate(rows):
    for j in range(3): M[i,j]=r[j]
N3,nul=M.nullspace(); print('linear relations among (fw_red, F_red, (beta+betab)/2):',nul); assert nul==1
v=[int(N3[j,0]) for j in range(3)]; k=inv(v[0]); v=[t*k%P for t in v]
print('relation: fw_red + (%s) F_red + (%s) (beta+betab)/2 = 0'%(rat(v[1]),rat(v[2])))
# a companion  delta w = lam * c * dS/dwbar  shifts F_red by lam*cF and fw_red by lam*2*c4 : it must drop out
assert (2*c4+v[1]*cF)%P==0; print('mass-stub companion (delta w ~ c dS_red/dwbar) drops out of the relation: PASS')
assert v[2]==1
M4=flint.nmod_mat(len(rows),4,P)
for i,r in enumerate(rows):
    for j in range(4): M4[i,j]=r[j]
assert M4.rank()==3; print('rank of the four readouts:',M4.rank(),'(the odd combination beta-betab is the free second generator)')
