import json,sys
for t in sys.argv[2:]:
    H=json.load(open(t+'.json')); print(t)
    for h in H[-int(sys.argv[1]):]: print('  %.5f K %.0f phi %.4f lapse %.5f F2 %.3f core %.4f %.4f T %.3f O0 %.0f xi2 %.0e'%(h['a'],h['K'],h['phi'],abs(h['gttz'])**.5,h['F2'],h['cs'],h['ct'],h['Ta'],h['O0'],h['xi2']))
