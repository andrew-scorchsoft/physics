import stable as st, numpy as np
S=st.State(*st.load());H=1/(1-S.D(1.));xi=H-1;C0=3;d=3
delta=C0/H*S.bh**3/S.qh;al=xi/3
print('stable-state.csv: xi',xi,'vB2',delta/4,'sharp',.75*np.exp(-2*al/(1-al)),'old',.75-xi/2)
