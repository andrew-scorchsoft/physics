"""Web chart: smallest radius of a stable star of two solar masses, from table.csv and curve.csv."""
import csv,sys,matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
ink,rust,teal='#173348','#ad471a','#007575'; km=2*1.476625
mpl.rcParams.update({'font.size':12,'text.color':ink,'axes.labelcolor':ink,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8da2ac'})
rd=lambda f:list(csv.DictReader(open(f))); T=[tuple(float(r[k]) for k in('s','lower','upper')) for r in rd('table.csv')]; c=[(float(r['s']),float(r['C_star'])) for r in rd('curve.csv')]
f,a=plt.subplots(figsize=(7.04,3.85)); f.subplots_adjust(left=.1,right=.98,bottom=.15,top=.97); a.set_axisbelow(True); a.grid(axis='y',color='#d9e5e9',lw=.8)
x=[p[0] for p in c]; y=[km/p[1] for p in c]; a.fill_between(x,7.5,y,color='#f3e3db',lw=0); a.plot(x,y,color=teal,lw=3)
a.plot(T[0][0],km/T[0][1],marker='D',ms=9,color=rust,mec='white',mew=1); a.annotate('10.9 km: the exact value we have a proof for',(T[0][0],km/T[0][1]),(11,9),textcoords='offset points')
a.text(.70,10.2,'Stable stars can exist up here',ha='center'); a.text(.55,8.1,'Too small: the star collapses',ha='center')
a.set(xlim=(.32,1.01),ylim=(7.5,11.6),xlabel='Fastest sound allowed, squared (speed of light = 1)',ylabel='Radius of the star (km)'); f.savefig(sys.argv[1],dpi=200)
