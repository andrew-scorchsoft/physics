from rt import *
def cls(f0,b,q,m2,S=30,full=False):
    ev=[lambda s,Y,*z:Y[1], lambda s,Y,*z:Y[5], lambda s,Y,*z:Y[6]]
    for v in ev: v.terminal=True
    ev[2].direction=1
    r=solve_ivp(rhs,(s0,S),centre(f0,b,q,m2),args=(q,m2),method='DOP853',rtol=1e-12,atol=1e-14,events=ev)
    c='T' if len(r.t_events[0]) else 'N' if len(r.t_events[1]) else 'U' if len(r.t_events[2]) else 'x'
    return (c,r) if full else c
if __name__=="__main__":
    q=8.16;m2=40.
    for f0 in (.2,.25,.28,.3,.35,.4):
        print(f0,''.join(cls(f0,b,q,m2) for b in np.arange(6.4,8,.04)),flush=True)
