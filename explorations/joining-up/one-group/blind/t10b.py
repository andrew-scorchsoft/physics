from slnc import *
import slnc,time,sys
# only n-ality class of the 10: i_V odd, i_W even, i_V-i_W = +-2 mod 5 (or conj)
def f(m):
    v=sum(i for t,i,_ in m if t=='V'); w=sum(i for t,i,_ in m if t=='W')
    if (v+w)%2==0: return False
    return (v-w)%5 in (2,3)
def E2():
    x=mk(lor(1,0,F10)); return add(odd(x),odd(swap(x)))
slnc.Echar=E2
V=lor(1,0,F5)
for D in range(3,int(sys.argv[1])+1):
    t=time.time(); print("class-10 D",D,"without anomaly",run(V,D,anom=False,filt=f),round(time.time()-t,1),flush=True)
