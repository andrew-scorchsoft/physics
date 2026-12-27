from thermo import *; H='../cl-heavy/'
for pat in ('bare_A_n8_a[67]*','bare_B_n8_a*','bare_C_n8_a*','r8_k*','r8b_k*','r8b_last*','v8lo*','v8hi*'):
    print(pat,[(round(float(a),4),round(float(p),5)) for a,p in sorted(pr_smooth(f) for f in glob.glob(H+pat+'.pkl' if not pat.endswith('*') else H+pat))])
