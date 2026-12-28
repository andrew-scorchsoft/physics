import numpy as np
exec(open('corner2.py').read().split("x=np.linspace")[0])
d=np.load('stab.npz'); th=d['th']; sig=d['sig']; S=d['S']
for m in (1,2,4,8,16,30):
    row=[]
    for b in (2,4,8,12):
        s=sig[b]; row.append((round(S[m,b]-2,4), round(float(th[m]*K(s/np.sqrt(th[m]))),4)))
    print(f"theta={th[m]:.3f}:", row)
