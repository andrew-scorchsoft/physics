from expo import *
s,U=scale_sol(.4,.01,2,22,hair=False); print('s(0.4)',[round(o[0].real,4) for o in modes(s,U,.4) if 0<o[0].real<1.2])
