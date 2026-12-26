"""Reruns the main numbers (about 40 s, one core). Writes results/*.csv."""
import csv, os
import numpy as np
from coupled import *
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','results')
KM=1.476625                                   # GM_sun/c^2 in km
ok=True
def check(name,val,lo,hi):
    global ok; g=lo<=val<=hi; ok&=g; print(('pass ' if g else 'FAIL ')+f'{name}: {val:.5g}  (wanted {lo:.4g} to {hi:.4g})')
def save(n,h,rows):
    with open(os.path.join(OUT,n),'w',newline='') as f: w=csv.writer(f); w.writerow(h); w.writerows(rows)
C=lambda g,l=1000:(lambda w,d:-d/(w/2))(*delay(V0,mix_eik,l,g))

# 1. reproduce the published bound (typo-corrected denominator, their gamma=0.9, omega=Lambda)
def second(l): return delay(V0,lambda x,J,w:dV0_paper(x,J,w,True),l,.9,True)
ls=np.array([1000,1300,1600,1900,2200.]); r=[]
for l in ls: w,d=second(l); r.append((np.log((w/2)**4/(-d)),np.log(w/2)))
lc=np.interp(0,[a for a,b in r],np.log(ls)); wc=np.exp(np.interp(0,[a for a,b in r],[b for a,b in r]))
check('published bound reproduced, alpha',1/wc**2,1.05e-5,1.15e-5)
J=np.exp(lc)*(np.exp(lc)+1); check('alpha*J at that crossing (expansion needs <<1)',J/wc**2,29,31)

# 2. mixing potential, two ways
J=200*201.; w=np.sqrt(.9*xmax(V0,J)[1])
check('V12 V21 against eikonal 9 A0^2 J^2/x^10',V12(2.,J)*V21(2.,J,w)/mix_eik(2.,J)**2,.999,1.001)
w,d=delay(V0,mix_eik,3000,.001); check('weak-field omega dT b^2/(alpha omega), theory 6',-d/w*3000*3001/w**2,6,6.4)
# Serra et al. (2205.08551) matrix entries |A|=4 a/b^2, phase 2 w rs sqrt2 |A| = 8 sqrt2 a w/b^2 ; alpha=4 sqrt2 a (rs=1)
check('Serra entries -> our phase 2 alpha w/b^2',8*2**.5/(4*2**.5),2,2)

# 3. direct integration against the two laws
rows=[]
for l,g,aj in ((30,.9,.1),(30,.9,1),(30,.9,10),(30,.9,30),(100,.9,30)):
    J=l*(l+1.); a=aj/J; wg,dd=wdT(l,g,a); q=delay(V0,lambda x,J,w:dV0_paper(x,J,w,True),l,g)[1]*a*a; c=-C(g,l)*wg*a
    rows.append((l,g,'%.4g'%a,aj,'%.5g'%dd.min(),'%.5g'%q,'%.5g'%c)); print('   ',rows[-1])
save('sgb_direct_check.csv','l gamma alpha alpha_J largest_advance_of_any_fixed_mixed_packet_vs_GR published_second_order_formula first_order_mixing'.split(),rows)
check('direct / second-order formula at alpha J=30',float(rows[-1][4])/float(rows[-1][5]),.12,.14)
check('direct / first-order at alpha J=30',float(rows[-1][4])/float(rows[-1][6]),.98,1.01)
wg,dd=wdT(212,.9,1/38.797**2); check('direct omega dT at corrected crossing',dd.min(),-1.01,-.99)

# 4. corrected bound: alpha_max=(kappa/(C eps))^2 ; kappa=1: advance of 1/omega, about a sixth of a cycle (paper) or 2/(1-gamma) (packet that fits under the barrier)
rows=[]
for g in (.3,.5,.7,.8,.9,.95,.99):
    c=C(g); k=2/(1-g)
    for e in (1,.5): rows.append((g,e,'%.4g'%c,'%.3g'%(1/(c*e)**2),'%.3g'%((k/(c*e))**2),'%.3g'%(1/(c*e)),'%.3g'%(k/(c*e))))
save('sgb_corrected_bound.csv','gamma eps C alpha_max_one_over_omega alpha_max_packet length_over_GM_one_over_omega length_over_GM_packet'.split(),rows)
C9=C(.9); check('corrected bound, same settings',1/C9**2,6.4e-4,6.8e-4)

# 5. published scalar limits against the highest frequency the theory may keep, omega_c GM = kappa/(C alpha), alpha=sqrt(zeta)
z=lambda s,m:16*np.pi*(s/(m*KM))**4
isco=lambda m2,M:2*6**-1.5*m2/M
f220=(1.5251-1.1568*.3**.1292)
gw25=lambda zz:zz*.022/.077
ev=[('GW230927_153832','sGB axial','ringdown',14.3,.238,f220,'2607.19293 table map_to_tgr_ringdown'),
    ('GW230927_153832','sGB polar','ringdown',9.1,.038,f220,'2607.19293 table map_to_tgr_ringdown'),
    ('GW230927_153832','dCS axial','ringdown',17.0,.030,f220,'2607.19293 table map_to_tgr_ringdown (its alpha = 4x ours)'),
    ('GW230927_153832','dCS polar','ringdown',21.0,.070,f220,'2607.19293 table map_to_tgr_ringdown (its alpha = 4x ours)'),
    ('GW250114_082203','dCS axial','ringdown',32.2,np.pi*(32.2/62.9/KM)**4,f220,'2509.08099 text; mass 62.9 from 2607.19293'),
    ('GW250114_082203','dCS polar','ringdown',40.1,np.pi*(40.1/62.9/KM)**4,f220,'2509.08099 text; mass 62.9 from 2607.19293'),
    ('GW250114_082203','sGB axial','ringdown','%.1f'%(62.9*KM*(gw25(.238)/16/np.pi)**.25),gw25(.238),f220,'OUR rough rescaling of 2607.19293 by the 0.022/0.077 widths; not published'),
    ('GW250114_082203','sGB polar','ringdown','%.1f'%(62.9*KM*(gw25(.038)/16/np.pi)**.25),gw25(.038),f220,'OUR rough rescaling of 2607.19293 by the 0.022/0.077 widths; not published'),
    ('GW230529_181500','sGB','inspiral',.28,z(.28,3.6),isco(3.6,5.0),'2406.03568 text; masses 3.6 and 1.4 from the same paper'),
    ('GW230627_015337','sGB','inspiral',1.11,.011,isco(1,2),'2612.13577 table I'),
    ('GW190814','sGB','inspiral',.64,.047,isco(2.6,25.8),'2612.13577 table I; masses 23.2 and 2.6 entered without a checked source'),
    ('GW150914','sGB','inspiral',11.44,.270,isco(1,2),'2612.13577 table I'),
    ('GW241127_061008','sGB','inspiral',12.1,.25,isco(1,2),'2607.19293 table map_to_tgr')]
rows=[]
for n,t,ph,s,zz,wu,src in ev:
    a=zz**.5; lo=1/(C9*a)/wu; hi=20/(C9*a)/wu
    rows.append((n,t,ph,s,'%.3g'%zz,'%.3g'%a,'%.3g'%wu,'%.2g'%lo,'%.2g'%hi,'%.0f'%((a/1.1e-5)**.5),'%.0f'%((a*C9**2)**.5),src)); print('   ',rows[-1][:-1])
save('scalar_limits.csv','event theory phase sqrt_alpha_km zeta alpha omega_used_GM cutoff_over_used_one_over_omega_gamma0.9 cutoff_over_used_packet_gamma0.9 length_over_published_bound length_over_corrected_bound_gamma0.9 source'.split(),rows)

# 6. T15-48: quartic shift of a 60-sun remnant (coefficients: github.com/pacmn91/BeyondKerrQNM, 2409.04517, l=m=2 n=0 fits)
def fit(n,chi):
    for r in csv.DictReader(open(os.path.join(OUT,'quartic_qnm_coefficients.csv'))):
        if r['operator_polarity']==n and float(r['spin'])==chi: return complex(float(r['re_M_domega']),float(r['im_M_domega']))
rows=[]; big=[]
for L,src in ((18.3,'2610.36728, 90% limit, GW230627_015337'),(5.0,'our cap: 0.6 GM of a 5.7-sun black hole')):
  for n in ('quartic_1','quartic_2'):
    for s in ('plus','minus'):
      for chi in (0.,.6,.7):
        wr=1.5251-1.1568*(1-chi)**.1292; wi=-wr/2/(.7+1.4187*(1-chi)**-.4990); dw=fit(n+'_'+s,chi); a=(L/60/KM)**6
        rows.append((L,n,s,chi,'%.4g'%(dw.real/wr),'%.3g'%(100*a*dw.real/wr),'%.3g'%(100*a*dw.imag/wi),src))
        if L==18.3 and chi==.7 and n=='quartic_1': big.append(abs(100*a*dw.real/wr))
save('quartic_ringdown_shift.csv','length_km operator polarity spin coefficient freq_shift_percent damping_rate_shift_percent source'.split(),rows)
check('smallest quartic-1 frequency shift in per cent, spin 0.7 (claim said below 0.01)',min(big),.0125,.0135)
check('largest',max(big),.027,.029)

# 7. ringdown precision needed for the limit itself to sit inside; independent of mass
rows=[]
for t,c in (('sGB axial',.238/.077),('sGB polar',.038/.077),('dCS axial',.030/.077),('dCS polar',.070/.077)):
    for nm,am in (('1/omega, gamma 0.9',1/C9**2),('packet, gamma 0.9',(20/C9)**2)):
        sg=am**2/c; rows.append((t,nm,'%.2g'%am,'%.2g'%sg,'%.2g'%(1.54/sg)))
save('precision_needed.csv','theory criterion alpha_max sigma_f220_needed snr_needed_scaled_from_GW230927'.split(),rows)
for r in rows: print('   ',r)

# 8. cubic and quartic lengths against published causality caps (caps assume waves up to the "strong" limit of 2401.05524)
rows=[]
for n,op,L,m,cap,src in (('GWTC-3 combined ringdown','cubic',34.3,60,2.8e-5**.25,'2411.17893 text; 60 suns is our stand-in mass'),
    ('GW150914 and GW200129 ringdown','cubic',38.2,60,2.8e-5**.25,'2205.05132 text; 60 suns is our stand-in mass'),
    ('GWTC-3 combined ringdown','quartic-1',35.0,60,.07**(1/6),'2411.17893 text; 60 suns is our stand-in mass'),
    ('GW150914 and GW200129 ringdown','quartic-1',51.3,60,.07**(1/6),'2205.05132 text; 60 suns is our stand-in mass'),
    ('GW230627_015337 inspiral','quartic-1',18.3,5.73,.07**(1/6),'2610.36728 table; smaller black hole mass from total 14.14 and eta 0.241')):
    x=L/m/KM; rows.append((n,op,L,m,'%.2f'%x,'%.2f'%cap,'%.1f'%(x/cap),src)); print('   ',rows[-1][:-1])
save('higher_curvature_limits.csv','event operator length_km mass_suns length_over_GM cap_over_GM_at_gamma0.9 ratio source'.split(),rows)

# 9. dependence on gamma, and the event verdicts (gamma_scan.py, event_scan.py)
import runpy
runpy.run_path(os.path.join(HERE,'gamma_scan.py'),run_name='__main__'); runpy.run_path(os.path.join(HERE,'event_scan.py'),run_name='__main__')
T={float(q['gamma']):q for q in csv.DictReader(open(os.path.join(OUT,'gamma_scan.csv')))}
check('gamma 0.99, corrected (referee 4.9e-6)',float(T[.99]['fixed_mixture_alpha']),4.8e-6,5.0e-6)
check('gamma 0.9, eigenchannel (referee 7.5e-4)',float(T[.9]['eigenchannel_alpha']),7.3e-4,7.7e-4)
check('smallest corrected/published at one gamma',min(1/float(q['published_over_fixed']) for q in T.values()),30,36)
E_=list(csv.DictReader(open(os.path.join(OUT,'event_verdicts.csv'))))
check('verdicts that survive every gamma and both tests',sum(q['verdict_all_gamma']!='undecided' for q in E_),0,0)
print('ALL PASS' if ok else 'SOMETHING FAILED')
