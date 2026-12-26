"""Turn the printed results into TESTS.csv. Arguments: open-half output files, then hidden output, then where to write."""
import csv, sys
NOTE = {'P25': 'Badly built: used raw fit files whose errors ignore noise. Replaced by P27', 'P26': 'Badly built, same reason as P25',
        'M13': 'Invalid p: our noise model misses the maps\' cleaning differences', 'M14': 'Invalid p: our noise model misses the maps\' cleaning differences',
        'P11': 'Expected: gas-column windows are shorter near the Sun', 'P24': 'Not locked: driven by imperfect profile models in the 800 MHz band',
        'M09': 'Run twice in the open half: -2.9% with approximate WMAP beams, then this with measured beams'}
hid = {l.split('|')[0]: l.rstrip('\n').split('|') for l in open(sys.argv[-2]) if l.count('|') == 4}
w = csv.writer(open(sys.argv[-1], 'w'), lineterminator='\n')
w.writerow('test,question,open_statistic,open_p,open_detail,hidden_statistic,hidden_p,hidden_detail,comment'.split(','))
for f in sys.argv[1:-2]:
    for l in open(f):
        if l.count('|') == 4:
            c = l.rstrip('\n').split('|'); h = hid.get(c[0]); c[4] = c[4].replace('np.float64(', '').replace('np.str_(', '').replace(')', '') if 'np.' in c[4] else c[4]
            w.writerow(c + (h[2:] if h else ['', '', 'not run']) + [NOTE.get(c[0], '')])
