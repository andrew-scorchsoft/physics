import re,glob,sys
t=''.join(open(f).read() for f in glob.glob(sys.argv[1]+'/log_*'))
g=lambda p:[float(x) for x in re.findall(p,t)]
print('cpu',sum(g(r'cpu=([\d.]+)')),'max cP/n',max(g(r'cP/n=([\d.e-]+)')),'min c',min(g(r'min c=([\d.e-]+)')),'min Zs-V',min(g(r'Zs-V=([\d.e-]+)')),'min r',min(g(r'min r=([\d.e-]+)')),'steps',sum(g(r'steps=(\d+)')))
