"""Plot the two controlled seed choices on exactly the same late background."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator

HERE=Path(__file__).resolve().parent
def main():
    records=list(csv.DictReader((HERE/'physical-seed-shape.csv').open()))
    sample=[r for r in records if r['coupled']=='True' and r['thermal']=='False' and float(r['k_Mpcinv'])<=260]
    k=np.array([float(r['k_Mpcinv']) for r in sample])
    w=np.array([float(r['wave_to_cold_P']) for r in sample])
    fine=np.geomspace(k.min(),k.max(),900)
    w=PchipInterpolator(np.log(k),w)(np.log(fine)); k=fine
    x=1.61*(100)**(1/18)*k/(9*np.sqrt(100))
    initial=(np.cos(x**3)/(1+x**8))**2
    fig,ax=plt.subplots(figsize=(6.8,3.6),layout='constrained')
    ax.semilogx(k,w,color='#00717d',lw=2.5,label='CDM transfer seeds at z = 99')
    ax.semilogx(k,w*initial,color='#b24e25',lw=2.4,label='Same seeds with a canonical wave cutoff')
    ax.axhline(.5,color='.65',lw=.8,ls='--'); ax.scatter([35.489,201.058],[.5,.5],c=['#b24e25','#00717d'],zorder=3)
    ax.annotate('35.49', (35.489,.5),(-8,9),textcoords='offset points',ha='right',color='#823510')
    ax.annotate('201.06', (201.058,.5),(-13,9),textcoords='offset points',ha='right',color='#00606d')
    ax.set(xlim=(3,265),ylim=(-.03,1.06),xlabel=r'Comoving wavenumber $k$ [Mpc$^{-1}$]',
           ylabel='Power / matched cold power at z = 5.9')
    ax.set_xticks([3,10,30,100,250],labels=['3','10','30','100','250'])
    ax.legend(loc='lower left',frameon=False,fontsize=9)
    ax.spines[['top','right']].set_visible(False)
    fig.savefig(HERE/'seed-response.pdf');fig.savefig(HERE/'seed-response.png',dpi=170)

if __name__=='__main__':
    main()
