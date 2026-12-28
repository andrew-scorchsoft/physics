# follow the throat family downwards in f0, tracking A0 by extrapolation
from zero2 import *
D,q,f0,A0,df=map(float,sys.argv[1:6]); n=int(sys.argv[6]); hist=[]
f=f0
while len(hist)<n and abs(df)>2e-7:
    g=A0 if len(hist)<2 else hist[-1][1]+(hist[-1][1]-hist[-2][1])/(hist[-1][0]-hist[-2][0])*(f-hist[-1][0])
    done=False
    for w in (1e-4,4e-4,2e-3):
        lo,hi=g-w,g+w
        if run(D,q*D,f,lo,xmax=14)[0]<=0 and run(D,q*D,f,hi,xmax=14)[0]>0:
            o=meas(D,q,f,np.array([lo,hi]))
            if o and o['gmin']<1e-3: done=True;break
    if done:
        hist.append((f,o['A0'],o['r'])); show(o); f+=df
        if len(hist)>1 and abs(hist[-1][2]-hist[-2][2])>0.02*o['r']: df/=1.6; 
    else: f-=df; df/=2; f+=df
