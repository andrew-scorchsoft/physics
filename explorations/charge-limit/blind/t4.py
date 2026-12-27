from ir import *
for a,q,De in ((.8,2,2),(1.,1.8,2),(2,2,2),(.8,4,4),(.8,6,6),(1.1,6,6)):
    s,U=scale_sol(a,q,De,26); P,T,d=frame(s,U,a); Q0,Q1,Q5,Q6=[ax(s,U[i])[0] for i in(0,1,5,6)]
    print(a,q,De,'Phi0 %.6f'%Q6,'c=%.5f'%(4*q**2*Q6**2*Q5**2/Q0*Q1),'last P*Q1',P[-1]*Q1,'xi2 %.1e'%d['xi2'].max(),flush=True)
