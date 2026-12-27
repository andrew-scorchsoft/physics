from crit import *
for x,b in [(1.5,1),(1.8,.1),(1.43,1),(1.5,.1),(1.4,1)]:
    Z=brentq(lambda Z:lif_b(x,Z)[0]-b,1/(1-2/x**2)+1e-6,1e7) if x*x>2 else None
    o=follow(x,b,3000,60);print(x,b,'Z',Z)
    for q in o[::max(1,len(o)//12)]+o[-1:]:print('   y,R,t,s,A',q,'t/s',round(q[2]/q[3],3) if q[3] else None,flush=True)
