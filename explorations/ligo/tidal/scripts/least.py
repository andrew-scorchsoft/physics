"""Least Lambda of the one-segment star against the cap s, and a first-order test that small changes to its matter only raise it.
Writes least_lambda.csv and local_test.csv"""
import csv,os
from love import *
O=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../results/')
def marginal(P,E,K,q0,tol=1e-11):
    a,b=.8*q0,1.25*q0
    for _ in range(55):
        m=.5*(a+b); r=star(P,E,K,m,tol); a,b=(m,b) if r and r['ok'] else (a,m)
    return star(P,E,K,a,tol)
def local(s,eps=1e-4,n=39):
    q=qmax(s); L0=marginal([0.],[1.],[1/s],q)['L']; C0=linear(s,q)['C']; out=[]
    for t in np.linspace(1/(n+1),1-1/(n+1),n):
        p=t*q; e=1+p/s; J=marginal([0,p],[1,e*(1+eps)],[1/s,1/s],q)                       # small density jump at p
        w=.02*q; f=1+eps*20; K=marginal([0,p,min(p+w,q*.9999)],[1,e,e+f*w/s],[1/s,f/s,1/s],q) if p+w<q*.999 else None   # softer slice
        out.append([s,t,(J['L']/L0-1)/eps,(J['C']/C0-1)/eps,(K['L']/L0-1)/(eps*20*w/s/e) if K else ''])
    return out
if __name__=='__main__':
    with open(O+'least_lambda.csv','w') as f:
        w=csv.writer(f); w.writerow('s central_eps_over_surface_eps C k2 Lambda'.split())
        for s in (.05,.1,.15,.2,.25,.3,1/3,.4,.45,.5,.55,.6,.65,.7,.75,.8,.85,.9,.95,1.): q=qmax(s); r=linear(s,q); w.writerow(['%.8g'%v for v in (s,1+q/s,r['C'],r['k2'],r['L'])]); print('%.4f %.6f %.5f'%(s,r['C'],r['L']))
    A=[]
    for s in (.1,1/3,.6,1.):
        T=local(s); A+=T; print('s=%.3f: dlnLambda per relative jump: min %.4f max %.4f; dlnC max %.4f; soft slice min %.4f'%(s,min(t[2] for t in T),max(t[2] for t in T),max(t[3] for t in T),min(t[4] for t in T if t[4]!='')))
    with open(O+'local_test.csv','w') as f: w=csv.writer(f); w.writerow('s p_over_pc dlnLambda_per_jump dlnC_per_jump dlnLambda_per_soft_slice'.split()); w.writerows([['%.6g'%v if v!='' else '' for v in t] for t in A])
