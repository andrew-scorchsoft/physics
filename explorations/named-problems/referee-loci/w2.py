# Why no Q8_R on the (7,2) walls: which right quaternions r are available there?  Box |n|<=5.
from allsym import *
l=file21; G=group(*l); gens=[Lift(Mi,l[0]),Lift(Mj,l[1])]; c=Counter(); cache={}
for n,a,h in roots(5):
    div=math.gcd(*[int(a.dot(et).dot(v)) for v in I0]); c[(div,tuple(sorted({x['rn'] for x in usable(h,G,gens,cache)})))]+=1
print('h=1:',sorted({x['rn'] for x in usable(IdI,G,gens,cache)})); print(dict(c))
