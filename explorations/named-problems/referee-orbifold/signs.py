from operators import *
for n,(ai,aj) in enumerate(ph_files()): print('file lift',n,'sign',np.round(run(ai,aj)[2],6),flush=True)
for n in (22,28,29,30,31): print(n,np.round(run(sols[n][:10],sols[n][10:])[2],6),flush=True)
