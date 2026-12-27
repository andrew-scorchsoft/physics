from exact import *
print('I Gram',GI.astype(int).tolist()); print('I basis'); [print([str(t) for t in v]) for v in I0]
for nm,l in (('lift0',file0),('lift21',file21)):
    M=Model(*l); r=M.count(I0); print(nm,'generic',r[:3],{h:(sum(x.values()) if h!='raw' else x) for h,x in r[3].items()})
# 6d Z2: Gamma=U+...: K_-1 det 4 sig (1,5).  find null pair: 6d point = p orthogonal to a hyperbolic plane U in K
