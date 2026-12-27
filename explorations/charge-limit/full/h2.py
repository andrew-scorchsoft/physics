from hair import *
import sys
# fixed a, lower q from the saved a=1 q=1 solution; also raise a at q=1
z=np.load('h_a1.000_q1.000.npz'); mode=sys.argv[1]
P=Prob(nw=20,ns=70,s0=-5,s1=9,n=1.)
if mode=='q':
    u,a,q2,ok=march(P,z['u'],1.,4.,[(1.,x) for x in (.97,.94,.92,.9,.89,.88,.87,.86,.85,.84,.83,.82,.81,.8,.78,.76)],'q-down',save='h_a%.3f_q%.3f.npz')
else:
    u,a,q2,ok=march(P,z['u'],1.,4.,[(x,1.) for x in (1.2,1.5,2.,2.5,3.,4.,5.,6.,8.,10.)],'a-up',save='h_a%.3f_q%.3f.npz')
