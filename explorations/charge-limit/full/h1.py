from hair import *
P=Prob(nw=20,ns=70,s0=-5,s1=9,n=1.)
u,q2,ok=seed(P,.6,[.3,.5])
u,a,q2,ok=march(P,u,.6,q2,[(.6,1.25),(.65,1.2),(.7,1.15),(.8,1.1),(.9,1.05),(1.,1.)],'A',save='h_a%.3f_q%.3f.npz')
