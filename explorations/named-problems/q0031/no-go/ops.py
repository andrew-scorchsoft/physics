import sys; sys.path.insert(0,"../solve")
from mkops import line
from math import pi
J=1/(2*pi*6**.5)
def john(m2): return f"J_{m2:g} 1.0 1.0 0 {m2*J!r} 0"
if sys.argv[1]=="tip":
    for e in (1.,.3,.1,.03): print(line(f"L5n_{e:g}",e,5,{4:230,5:-80},0))
    for m2 in (.5,1.,2.,4.): print(john(m2))
else:
    for e in (.3,.1):
        for m in (0,1): print(line(f"L5{'nV'[m]}_{e:g}",e,5,{4:230,5:-80},m))
    print(john(1.)); print(f"J0 1.0 1.0 0 {J!r} 2")
