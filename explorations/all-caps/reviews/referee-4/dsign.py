# D=b-b_L at equal (v,y), kp=1,s=1, soft k, theta=.3 near the centre
import numpy as np
def run(th,k,vt,h=2e-3):
    r0=1e-6;x=.5*np.log(r0);e0=1-k*th;u=np.array([r0/3,r0*th,3*(1+th)*r0])
    def f(u,x):
        v,y,b=u;z=np.exp(2*x)*e0+k*y;E=1/(1-2*v);g=(v+y)*E;w=y+z
        return np.array([z-v,2*y-w*g,-w*(g*g+(4*v+2*y)*E)+b*(5-2*g-w*E)-b*b/w])
    def st(u,x,h):
        a=f(u,x);b=f(u+h/2*a,x+h/2);c=f(u+h/2*b,x+h/2);d=f(u+h*c,x+h);return u+h/6*(a+2*b+2*c+d)
    while True:
        n=st(u,x,h)
        if n[0]>=vt:
            lo,hi=0,h
            for _ in range(45):
                m=(lo+hi)/2
                if st(u,x,m)[0]>=vt:hi=m
                else:lo=m
            return st(u,x,hi)
        u=n;x+=h
for k in (1.5,2,4,8,20):
    for vt in (.0005,.002,.01):
        # allow k*th>1? then eps at p=0 negative but centre local expansions fine
        s=run(.3,k,vt);lo,hi=.1,.99
        for _ in range(45):
            m=(lo+hi)/2;l=run(m,1,vt)
            if l[1]<s[1]:lo=m
            else:hi=m
        print(k,vt,'D/v^3 =',(s[2]-l[2])/vt**3)
