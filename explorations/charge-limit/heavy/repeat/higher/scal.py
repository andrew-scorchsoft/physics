from meas import *
def tab(fs):
    O=[meas(f) for f in fs]; O=[o for o in O]; O.sort(key=lambda o:o['a']); pr=None
    print('  a        redshift   dln/dlna  phi0     q2A2/h0 K0     Kmax(z,r)            E2max   rho/a2  | core e^1: r eq pole | e^3: r eq pole | half phi: r eq pole | xi2')
    for o in O:
        sl=np.log(o['red']/pr['red'])/np.log(o['a']/pr['a']) if pr else np.nan; pr=o; s=[o[k] for k in ('s1.0','s3.0','sphi')]
        print('%8.4f %.3e %7.2f  %.5f %.3f %6.2f %7.2f(%.2f,%.2f) %.4f %.5f |'%(o['a'],o['red'],sl,o['phi0'],o['p20'],o['K0'],o['Kmax'],o['Kz'],o['Kr'],o['E2m'],o['rho']),' | '.join('%.4f %.4f %.4f'%(x['rA'],x['eq']/x['rA'],x['pol']/x['rA']) for x in s),'| %.0e nc%d'%(o['xi2'],o['nc']),flush=True)
if __name__=='__main__': tab(sys.argv[1:])
