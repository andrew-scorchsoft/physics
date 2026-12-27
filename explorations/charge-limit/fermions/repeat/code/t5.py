from trace import *
r=trace(1.0,1e4);print(r[-12:])
R0=r[-1,0];
for dl in [-.05,0,.05]:
    print(dl,[(round(w,5),np.round(F((R0+dl,w),1.,1e4,1e-11)[0],4),round(F((R0+dl,w),1.,1e4,1e-11)[1],4)) for w in np.linspace(.99,1.03,41)])
