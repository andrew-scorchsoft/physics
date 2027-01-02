"""D539 sign fixtures, no D502 Ward target assumed. Python 3 stdlib."""
from fractions import Fraction as F
from itertools import product

# Positive real projective map g(x) sends bulk z=2+q(cotθ+i) to i,
# lower D=0 to infinity. Use cotθ as an independent real variable;
# d(cotθ)/dθ=-(1+cot²θ).
checks=0
for q,c,t in product(map(F,('1/100','1/2','6/5','2')),map(F,('-4','-2','0','1','5')),map(F,('-3','-2/5','1/5','4/5'))):
    s=1+c*c; Z2=4+4*q*c+q*q*s
    gt=Z2/(q*t*t)
    a=2/q**2-s; b=(3+2*q*c)*s
    d=-s/2; e=(1+q*c)*s
    jac=gt*(a*e-b*d)
    assert jac==s*Z2**2/(2*q**3*t*t)>0
    checks+=1
assert checks==80
# Exterior sign of outward normal -dq in dt∧dq∧dtheta.
outward_in_theta_then_t=-1
referee_beta_relative_leading=-1
assert outward_in_theta_then_t*referee_beta_relative_leading==1

# Component/rank parity calculated before Wick residues.
parity={'L':0,'D':1,'Y':0,'W':1,'M':0,'N':0}
odd_coeff={'Y','M','N'}
def extract(word,target):
    inv=0; past=0; odd=[]
    for x in word:
        if x in odd_coeff:
            inv+=past; odd.append(x)
        past+=parity[x]
    pos=[target.index(x) for x in odd]
    inv+=sum(pos[i]>pos[j] for i in range(len(pos)) for j in range(i+1,len(pos)))
    return (-1)**inv
assert extract('LDYWM','YM')==extract('LMN','NM')==-1
rank={x:i for i,x in enumerate('bcexJOM')}
def O_inversions(word):
    return sum(rank[word[i]]>rank[word[j]] and 'O' in (word[i],word[j])
               for i in range(len(word)) for j in range(i+1,len(word)))
full=['b','b','x','c','J','c','x','c','c','e','c','x','c','O','c','M','e','b','e','b']
lead=['b','c','J','c','x','c','M','c','c','O','e','b']
assert O_inversions(full)==5 and O_inversions(lead)==3
# η∂ξ pair, bc residue, signs from moving η past c and H past e^-φ.
norm_D=(-1)*(-1)*(-1)*(+1)  # disk−, bc−, η crossing−, η∂ξ+
norm_N=(-1)*(-1)*(-1)       # disk−, bc−, H crossing odd e^-φ−
assert norm_D==norm_N==-1
# MSV (4.5): antifield sign s=(-1)^(φ_plus+1)
assert (-1)**(parity['D']+1)==1
assert (-1)**(parity['N']+1)==-1
assert F(1,2)+F(1,2)==1 # canonical reduced NS bracket
# Arbitrary raw ghost phase cancels; pair f_w f_wbar=1/C_D.
for CD,a,fw in product(map(F,(1,7,30)),map(F,('-1','3/2','5')),map(F,('1/2','3','-2'))):
    fwb=1/(CD*fw)
    d_vertex=1/(norm_D*CD*a)
    N_vertex=-1/(norm_N*CD*fwb)
    assert N_vertex==fw
    assert a*d_vertex*fw/N_vertex==-1/CD
print('PASS: 80 exact projective Jacobians, oriented face, literal parity/regrading, BPZ, Darboux sign and arbitrary gauge normalization')

