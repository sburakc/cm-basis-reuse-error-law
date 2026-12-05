"""G1 (2-D): comparison of the preregistered predictions with the MoM floor."""
import json, os
K = os.path.dirname(os.path.abspath(__file__))
on = json.load(open(os.path.join(K, '..', 'results', 'g1_prereg_2d.json')))
outbase = []
for pol in ('TM', 'TE'):
    m = json.load(open(os.path.join(K, '..', 'results', 't1_%s.json' % pol.lower())))
    mom = {}
    for d in m['cases']:
        for a in d['angles']:
            mom[(d['w'], round(d['p'], 4), d['D'], a['theta'])] = a['floor']
    for r in on['cases']:
        if r['pol'] != pol: continue
        key = (r['w'], round(r['p'], 4), r['D'], r['theta'])
        if key not in mom: continue
        s = dict(pol=pol, w=r['w'], p=r['p'], D=r['D'], theta=r['theta'], mom=mom[key])
        for k in ('leading', 'second', 'static4', 'static', 'full'):
            if k in r: s[k] = r[k]; s['o_' + k] = r[k] / mom[key] - 1
        outbase.append(s)
json.dump(outbase, open(os.path.join(K, '..', 'results', 'g1_comparison_2d.json'), 'w'), indent=1)
import sys
for s in outbase:
    if (len(sys.argv) > 1) or (s['w'] == 2 and abs(s['p'] - 0.5) < 1e-9):
        print('%s w=%g p=%.3f D=%-6g th=%2d mom=%.4e ' % (s['pol'], s['w'], s['p'], s['D'], s['theta'], s['mom']) +
              ' '.join('%s%+6.1f%%' % (k[:3], 100 * s['o_' + k]) for k in ('leading', 'second', 'static', 'full') if 'o_' + k in s))
