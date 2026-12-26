"""compare.py -- entry-by-entry comparison of the rebuild (OUTDIR/REBUILD.json) with the data files of the article.
Writes OUTDIR/COMPARE.json; exit status 0 iff every comparison is equal.

Every operator is compared as the full list of sparse rows (data-file format: row x = sorted [y, count] pairs) in
the class coordinates of the data files (the ids order of FLAGS177.json and OPS5.json); permutations as index lists;
weights as "p/q" strings.  Also compared per local lattice: the multiset of (source class, label, target class) of
the transports stored in PLACE3/5/13/19/41/47.json against the rebuilt witnesses.

usage: python -I -B compare.py OUTDIR [--data DATADIR]      (DATADIR defaults to ../data next to this folder)
"""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
if len(sys.argv) < 2 or sys.argv[1].startswith('--'):
    raise SystemExit(__doc__)
OUT = Path(sys.argv[1])
DATA = Path(sys.argv[sys.argv.index('--data') + 1]) if '--data' in sys.argv else HERE.parent / 'data'


def load(name):
    return json.loads((DATA / name).read_bytes())


def perm_rows(perm):
    return [[[y, 1]] for y in perm]


def main():
    reb = json.loads((OUT / 'REBUILD.json').read_bytes())
    up = reb['operators']['conductor15']
    lo = reb['operators']['conductor5']
    res = {}
    e = load('ENDPOINTS.json')
    res['ENDPOINTS.vertex_orders'] = [c['o_order'] for c in reb['classes']['conductor15']] == e['vertex_orders']
    f5 = load('FLAGS5.json')
    res['FLAGS5.aut_orders'] = [c['o_order'] for c in reb['classes']['conductor5']] == f5['aut_orders']
    res['FLAGS5.chiral_classes'] = sum(c['chiral'] for c in reb['classes']['conductor5']) == f5['chiral_classes']
    res['FLAGS5.mass'] = reb['mass']['conductor5_sum_inverse_O'] == f5['mass']
    res['ENDPOINTS.vertex_mass'] = reb['mass']['conductor15_sum_inverse_O'] == e['vertex_mass']

    f177 = load('FLAGS177.json')
    res['FLAGS177.ids'] = reb['ids']['conductor15'] == f177['ids']
    res['FLAGS177.swap'] = up['swap'] == f177['swap']
    res['FLAGS177.iota'] = up['iota'] == f177['iota']
    for k in ('ids', 'swap', 'iota'):
        mine = reb['ids']['conductor5'] if k == 'ids' else lo[k]
        res['FLAGS5.' + k] = mine == f5[k]

    o13 = load('OPS13.json')
    res['OPS13.ids'] = o13['ids'] == reb['ids']['conductor15']
    res['OPS13.swap'] = o13['swap'] == up['swap']
    res['OPS13.iota'] = o13['iota'] == up['iota']
    res['OPS13.weights'] = o13['weights'] == reb['weights']['conductor15']
    for mine, key in (('TP13', 'TP'), ('TPp13', 'TPprime'), ('B7', 'B7'), ('B11', 'B11'), ('T61', 'T61'),
                      ('B13', 'B13')):
        res['OPS13.' + key] = (up[mine] == o13[key]) if mine in up else 'NOT_RUN'
    o19 = load('OPS19.json')
    for mine, key in (('TP19', 'TQ'), ('TPp19', 'TQprime'), ('B19', 'BQ')):
        res['OPS19.' + key] = (up[mine] == o19[key]) if mine in up else 'NOT_RUN'
    o41 = load('OPS41_LIGHT.json')
    res['OPS41_LIGHT.TQ'] = up['TP41'] == o41['TQ']
    res['OPS41_LIGHT.TQprime'] = up['TPp41'] == o41['TQprime']
    i47 = load('INDEPENDENT47.json')
    res['INDEPENDENT47.TQ'] = up['TP47'] == i47['TQ']
    res['INDEPENDENT47.TQprime'] = up['TPp47'] == i47['TQprime']
    res['INDEPENDENT47.sqrt61'] = i47['sqrt61_mod_Q'] == 22

    for p in (13, 19, 41, 47):
        pl = load('PLACE%d.json' % p)
        res['PLACE%d.operators[-1]' % p] = up['TP%d' % p] == pl['operators']['-1']
        res['PLACE%d.operators[1]' % p] = up['TPp%d' % p] == pl['operators']['1']
        wit = json.loads((OUT / ('WITNESS_conductor15_R%d.json' % p)).read_bytes())
        res['PLACE%d.maps' % p] = len(wit) == pl['maps'] == len(pl['transports'])
        res['PLACE%d.transport_multiset(i,label,j)' % p] = (
            Counter((t[0], t[1], t[2]) for t in pl['transports']) == Counter((w[0], w[1], w[2]) for w in wit))
    for l, mine in ((3, 'tau3'), (5, 'tau5')):
        pl = load('PLACE%d.json' % l)
        res['PLACE%d.operators[0]' % l] = up[mine] == pl['operators']['0']
        wit = json.loads((OUT / ('WITNESS_conductor15_%s.json' % mine)).read_bytes())
        res['PLACE%d.transport_multiset(i,j)' % l] = (
            Counter((t[0], t[2]) for t in pl['transports']) == Counter((w[0], w[2]) for w in wit))

    m = load('MAPS_R179.json')
    res['MAPS_R179.ids15'] = m['ids15'] == reb['ids']['conductor15']
    res['MAPS_R179.ids5'] = m['ids5'] == reb['ids']['conductor5']
    res['MAPS_R179.A'] = m['A'] == reb['operators']['maps_alpha']
    res['MAPS_R179.B'] = m['B'] == reb['operators']['maps_beta']
    res['MAPS_R179.tau3'] = perm_rows(m['tau3']) == up['tau3']
    res['MAPS_R179.tau5'] = perm_rows(m['tau5']) == up['tau5']
    res['MAPS_R179.weights15'] = m['weights15'] == reb['weights']['conductor15']
    res['MAPS_R179.weights5'] = m['weights5'] == reb['weights']['conductor5']

    o5 = load('OPS5.json')
    res['OPS5.ids'] = o5['ids'] == reb['ids']['conductor5']
    res['OPS5.swap'] = o5['swap'] == lo['swap']
    res['OPS5.iota'] = o5['iota'] == lo['iota']
    res['OPS5.weights'] = o5['weights'] == reb['weights']['conductor5']
    for key in sorted(o5['ops']):
        mine = key
        if key.startswith('TPp'):
            mine = 'TPp' + key[3:]
        res['OPS5.ops.' + key] = (lo[mine] == o5['ops'][key]) if mine in lo else 'NOT_RUN'

    ot = load('OLD_THREE.json')
    wa = json.loads((OUT / 'WITNESS_maps_alpha.json').read_bytes())
    wb = json.loads((OUT / 'WITNESS_maps_beta.json').read_bytes())
    res['OLD_THREE.overlattices'] = len(wa) == ot['overlattices'] == 120
    res['OLD_THREE.sublattices'] = len(wb) == ot['sublattices'] == 120

    bad = [k for k, v in res.items() if v is not True and v != 'NOT_RUN']
    out = {'comparisons': res, 'count': len(res), 'equal': sum(v is True for v in res.values()),
           'not_run': [k for k, v in res.items() if v == 'NOT_RUN'], 'unequal': bad,
           'rebuild_sha256': hashlib.sha256((OUT / 'REBUILD.json').read_bytes()).hexdigest()}
    (OUT / 'COMPARE.json').write_text(json.dumps(out, indent=1, sort_keys=True) + '\n', encoding='ascii', newline='\n')
    print(json.dumps({k: out[k] for k in ('count', 'equal', 'not_run', 'unequal')}, indent=1))
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
