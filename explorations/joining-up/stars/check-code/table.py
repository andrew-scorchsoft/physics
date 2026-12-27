"""Collects the saved runs into results.txt. usage: table.py fits.jsonl mocks.log bfsum.txt"""
import json,sys
b={}
for l in open(sys.argv[1]):
    z=json.loads(l); d,c,x,nt,N,gw,m,s=z['job'].split(';'); q=c+x; k=(d,nt,gw,m); b.setdefault(k,{}); b[k][q]=min(b[k].get(q,9e9),z['chi2'])
print('Best fits over all matter searched, lowest of the runs made. nt: density nuclear theory is trusted to, in units of saturation.'); print('%-10s %4s %5s %4s | %7s %7s %7s | %6s %6s'%('data','nt','tides','mass','s<=1/3','s<=1','p<=e/3','gap1/3','gapneg'))
for k,v in b.items(): f=min(v.values()); print('%-10s %4s %5s %4s | %7.2f %7.2f %7.2f | %6.2f %6.2f'%(*k,v['1/3-'],f,v['11/3'],v['1/3-']-f,v['11/3']-f))
print('\nMock data (mocks.py, about 19,000 pieces of matter for each limit, 4,000 mocks)'); [print(l.strip()) for l in open(sys.argv[2]) if 'mocks' in l or 'real data' in l]
print('\nBayes factors (bayes.py, 200,000 draws for each prior; the "only" columns still need a heaviest star above 1.85 Suns)'); [print(l.strip()) for l in open(sys.argv[3])]
