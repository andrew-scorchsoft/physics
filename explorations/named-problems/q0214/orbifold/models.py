"""Print explicit data for one n_V=11 and one n_V=7 model, with untwisted counts from characters and the gap in each twisted sector."""
from test_frames import *
# untwisted: characters of Q8 on 6 = 2 x C^3
tr={'1':(6,1),'-1':(-6,1),'q':(0,6)}   # trace, class size (i,j,k and inverses share it); g^2: q->-1, g^3: q->q^-1
def ext(t1,t2,t3): return (t1*t1-t2)/2-1,(t1**3-3*t1*t2+2*t3)/6-t1
c={'1':ext(6,6,6),'-1':ext(-6,6,-6),'q':ext(0,-6,0)}
print('untwisted n_V=%g n_H(14\')=%g'%tuple((c['1'][t]+c['-1'][t]+6*c['q'][t])/8 for t in (0,1)))
s=Setup(*FR['5d-111p']); L=list(s.lifts())
print('ambient coords (n,w; l1..l4; r1..r4), form 2nw+l^2-r^2; basis columns of Gamma:'); print(sp.Matrix(s.P).T.tolist())
print('M_i=',s.Mi.tolist()); print('M_j=',s.Mj.tolist())
for b in (0,21):
    k,i,j=L[b]; r=s.spectrum(i,j)
    print('lift',b,'phases a_i',[str(x) for x in i.a],'a_j',[str(x) for x in j.a])
    print('   level matching',r['lm'],{x:'n_H %.2f n_V %.2f'%(r[x][0].real/4,r[x][1].real/4) for x in ('-1','i','j','k')})
t=Setup(*FR['5d-111']); k,i,j=next(t.lifts()); r=t.spectrum(i,j); print('frame 111, lift 0:',{x:'n_H %.2f n_V %.2f'%(r[x][0].real/4,r[x][1].real/4) for x in ('-1','i','j','k')})
