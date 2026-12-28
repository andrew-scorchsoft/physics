import numpy as np
S='state/'
Q=np.loadtxt(S+'qminpub.dat');Q=Q[11:]
fe={8.5:.9552,9:.9755,9.5:.9849,9.7:.9878,9.8:.9889,9.9:.9900,10:.9915}
fold={8.5:.95523,9:.97473,9.5:None,9.7:.98213,9.8:.98220,9.9:.98208,10:.98180}
for a in fold: print(a,'v3',round(np.interp(a,Q[:,0],Q[:,1]),4),'FE',fe.get(a),'fold',fold[a])
