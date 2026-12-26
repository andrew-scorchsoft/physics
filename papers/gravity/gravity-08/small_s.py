"""Critical linear star against the Bonnor-Ebert sphere. Writes small_s.csv."""
import csv,numpy as np
from stars import cstar
with open('small_s.csv','w') as f:
    o=csv.writer(f); o.writerow(['s','C_star','C_star_over_s','centre_to_surface_density'])
    for s in list(np.geomspace(.001,1,25))+[1/3]:
        c,q=cstar(s); o.writerow(['%.8f'%s,'%.9f'%c,'%.6f'%(c/s),'%.5f'%(1/(1-q/s))])
