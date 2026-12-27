import sys
from family import solve
def line(nm,eps,L,free,mode):
    b,a=solve(L,free); r=6**.5
    return " ".join([nm,repr(eps),repr(float(a)/r),str(L)]+[repr(float(x)/r) for x in b]+[str(mode)])
def two(nm,eps,mode): return f"{nm} {eps} -2.0 2 4.0 -8.0 4.0 {mode}"
if __name__=="__main__":
    E=[1.,.3,.1,.03,.01,.003]
    if sys.argv[1]=="4":
        for mode in (0,1):
            for e in E:
                print(line(f"L3{'nV'[mode]}_{e:g}",e,3,{},mode)); print(line(f"L5{'nV'[mode]}_{e:g}",e,5,{4:230,5:-80},mode))
    else:
        for mode in (0,1):
            for e in E: print(two(f"D2{'nV'[mode]}_{e:g}",e,mode))
