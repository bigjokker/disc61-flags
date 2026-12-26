"""rebuild.py -- standard-library rebuild of every operator of the article from the Gram matrices.

Inputs: the 60 conductor-15 Gram matrices (data/ENDPOINTS.json, key `grams`) and the 13 conductor-5 Gram matrices
(data/FLAGS5.json, key `grams`).  No other input is read.
Outputs, all in OUTDIR: REBUILD.json (class data, flags, weights, all operator matrices in the sparse row format of
the data files), WITNESS_*.json (one record per local lattice: [source class, key, target class, C, marks] with
C = scale * T * H^-T; for Swap [source class, 0, target class, T, H, mark]), and a summary on stdout.

usage: python -I -B rebuild.py OUTDIR [--data DATADIR] [--quick]
       (DATADIR defaults to ../data next to this folder; --quick skips the control operators B13 and B19)
"""
import hashlib
import json
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lat4  # noqa: E402
import native  # noqa: E402
from lat4 import require  # noqa: E402


def parse_args(argv):
    if len(argv) < 2 or argv[1].startswith('--'):
        raise SystemExit(__doc__)
    out = Path(argv[1])
    data = HERE.parent / 'data'
    if '--data' in argv:
        data = Path(argv[argv.index('--data') + 1])
    return out, data, '--quick' in argv


SQRT61 = {3: 1, 13: 3, 19: 2, 41: 15, 47: 22}       # least square root of 61 mod p (README, Conventions)
ROOT_DET = {15: 15, 5: 5}                           # sqrt(det G / 61) at the two levels


def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


class Level(object):
    def __init__(self, name, grams):
        self.name = name
        self.grams = [[list(map(int, r)) for r in g] for g in grams]
        self.cl = lat4.Classifier(self.grams)
        self.cd = [native.class_data(g) for g in self.grams]
        self.ids = native.flag_ids(self.cd)
        self.pos = {x: k for k, x in enumerate(self.ids)}
        self.flag_id = native.make_flag_id(self.cd)
        self.w = native.weights(self.cd, self.ids)


def transports(src, tgt, constructor, key_fn=None):
    """Per source class: list of (j, detT, marks, C, key)."""
    res = []
    for i, g in enumerate(src.grams):
        row = []
        for H, A, scale, extra in constructor(g):
            j, sg, marks, C = native.place(tgt.cl, src.cd, tgt.cd, i, H, A, scale)
            row.append((j, sg, marks, C, key_fn(extra) if key_fn else 0))
        res.append(row)
    return res


def images(src, tgt, trans, i, s, a, which=None):
    cnt = Counter()
    for j, sg, marks, C, key in trans[i]:
        if which is not None and s * key != which:
            continue
        cnt[tgt.flag_id(j, s * sg, marks[a])] += 1
    return cnt


def operator(src, tgt, trans, which=None):
    rows = []
    for (i, s, r) in src.ids:
        cnt = images(src, tgt, trans, i, s, r, which)
        rows.append(sorted([tgt.pos[y], m] for y, m in cnt.items()))
    return rows


def rep_independent(src, tgt, trans, which=None):
    """The image multiset may not depend on the representative of a flag class (all s, all five marks)."""
    for i in range(len(src.grams)):
        for s in (1, -1):
            for a in range(5):
                j0, s0, r0 = src.flag_id(i, s, a)
                w = None if which is None else which
                lhs = images(src, tgt, trans, i, s, a, w)
                # the label of a ruling is read in the frame of the oriented lattice: compare with the folded flag
                rhs = images(src, tgt, trans, j0, s0, r0, w)
                if lhs != rhs:
                    return False
    return True


def swap_data(lev):
    out = []
    for i, g in enumerate(lev.grams):
        row = []
        for v in lev.cd[i]['pts']:
            H, A, k = native.two_neighbour(g, v)
            j, T = lev.cl.classify(A)
            Hinv = lat4.inverse(H)
            c = [4 * Hinv[k][b] for b in range(4)]          # 4 e_k H^-1: the back vector 2 e_k in the basis H/2
            require(all(x.denominator == 1 for x in c), 'failed: all(x.denominator == 1 for x in c)')
            w = [sum(T[r][b] * int(c[b]) for b in range(4)) for r in range(4)]
            row.append((j, lat4.det(T), lev.cd[j]['index'][tuple(x % 2 for x in w)], T, H))
        out.append(row)
    return out


def perm_of(lev, fn):
    return [lev.pos[fn(*x)] for x in lev.ids]


def witness_records(trans):
    rec = []
    for i, row in enumerate(trans):
        for j, sg, marks, C, key in row:
            rec.append([i, key, j, C, marks])
    return rec


def main():
    OUT, DATA, quick = parse_args(sys.argv)
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    timing = {}
    e = json.loads((DATA / 'ENDPOINTS.json').read_bytes())
    f5 = json.loads((DATA / 'FLAGS5.json').read_bytes())
    up = Level('conductor15', e['grams'])
    lo = Level('conductor5', f5['grams'])
    timing['class_data'] = round(time.time() - t0, 2)
    print('flags', len(up.ids), len(lo.ids), flush=True)

    ops = {'conductor15': {}, 'conductor5': {}}
    wit = {}
    checks = {}

    def lam(x):
        return x['lambda']

    for lev in (up, lo):
        L = lev.name
        sw = swap_data(lev)
        SW = perm_of(lev, lambda i, s, r: lev.flag_id(sw[i][r][0], s * sw[i][r][1], sw[i][r][2]))
        IO = perm_of(lev, lambda i, s, r: lev.flag_id(i, -s, r))
        ops[L]['swap'] = SW
        ops[L]['iota'] = IO
        checks[L + '_swap_involution'] = all(SW[SW[a]] == a for a in range(len(SW)))
        checks[L + '_iota_involution'] = all(IO[IO[a]] == a for a in range(len(IO)))
        wit[L + '_swap'] = [[i, 0, j, T, H, a2] for i, row in enumerate(sw) for (j, sg, a2, T, H) in row]
        cons = [('B7', lambda g: native.kneser_neighbours(g, 7), None),
                ('B11', lambda g: native.kneser_neighbours(g, 11), None),
                ('T61', lambda g: native.sublattices_ramified(g, 61), None),
                ('tau5', lambda g: native.partial_dual(g, 5), None)]
        if L == 'conductor15':
            cons.append(('tau3', lambda g: native.partial_dual(g, 3), None))
            primes = (13, 19, 41, 47)
        else:
            cons.append(('B3', lambda g: native.kneser_neighbours(g, 3), None))
            primes = (3, 13, 19, 41, 47)
        for p in primes:
            cons.append(('R%d' % p, (lambda pp: lambda g: native.rulings(g, pp, ROOT_DET[15 if L == 'conductor15'
                                                                                         else 5], SQRT61[pp]))(p),
                         lam))
        if not quick:
            cons.append(('B13', lambda g: native.kneser_neighbours(g, 13), None))
            cons.append(('B19', lambda g: native.kneser_neighbours(g, 19), None))
        for name, fn, key_fn in cons:
            t1 = time.time()
            tr = transports(lev, lev, fn, key_fn)
            if key_fn is None:
                ops[L][name] = operator(lev, lev, tr)
                checks['%s_%s_rep_independent' % (L, name)] = rep_independent(lev, lev, tr)
            else:
                p = int(name[1:])
                ops[L]['TP%d' % p] = operator(lev, lev, tr, -1)
                ops[L]['TPp%d' % p] = operator(lev, lev, tr, 1)
                checks['%s_%s_rep_independent' % (L, name)] = (rep_independent(lev, lev, tr, -1)
                                                               and rep_independent(lev, lev, tr, 1))
            if name not in ('B13', 'B19'):
                wit['%s_%s' % (L, name)] = witness_records(tr)
            timing['%s_%s' % (L, name)] = round(time.time() - t1, 2)
            print(L, name, 'done', flush=True)

    # the two maps at 3, from conductor-15 flags to conductor-5 flags
    for name, fn in (('alpha', native.overlattices3), ('beta', native.sublattices3)):
        t1 = time.time()
        tr = transports(up, lo, fn)
        ops['maps_' + name] = operator(up, lo, tr)
        checks['maps_%s_rep_independent' % name] = rep_independent(up, lo, tr)
        wit['maps_' + name] = witness_records(tr)
        timing['maps_' + name] = round(time.time() - t1, 2)
        print('map', name, 'done', flush=True)

    classes = {}
    for lev in (up, lo):
        classes[lev.name] = [{'o_order': c['o_order'], 'so_order': c['so_order'], 'chiral': c['chiral'],
                              'pts': [list(v) for v in c['pts']], 'rep': c['rep'], 'size': c['size'],
                              'tau': list(c['tau']) if c['tau'] else None} for c in lev.cd]
    reb = {'inputs_sha256': {'data/ENDPOINTS.json': sha_file(DATA / 'ENDPOINTS.json'),
                             'data/FLAGS5.json': sha_file(DATA / 'FLAGS5.json')},
           'conventions': 'README.md Conventions; sqrt61 mod p: ' + json.dumps(SQRT61) + '; root_det 15 / 5',
           'classes': classes,
           'ids': {up.name: [list(x) for x in up.ids], lo.name: [list(x) for x in lo.ids]},
           'weights': {up.name: [str(x) for x in up.w], lo.name: [str(x) for x in lo.w]},
           'mass': {up.name: str(sum(up.w)), lo.name: str(sum(lo.w)),
                    up.name + '_sum_inverse_O': str(sum(Fraction(1, c['o_order']) for c in up.cd)),
                    lo.name + '_sum_inverse_O': str(sum(Fraction(1, c['o_order']) for c in lo.cd))},
           'operators': ops, 'checks': checks,
           'classifications': {up.name: up.cl.calls, lo.name: lo.cl.calls}}
    (OUT / 'REBUILD.json').write_text(json.dumps(reb, separators=(',', ':'), sort_keys=True) + '\n',
                                      encoding='ascii', newline='\n')
    (OUT / 'TIMING.json').write_text(json.dumps(timing, indent=1, sort_keys=True) + '\n', encoding='ascii', newline='\n')
    for k, v in wit.items():
        (OUT / ('WITNESS_%s.json' % k)).write_text(json.dumps(v, separators=(',', ':')) + '\n', encoding='ascii', newline='\n')
    print('checks all true:', all(checks.values()), [k for k, v in checks.items() if not v], flush=True)
    print('REBUILD.json sha256', hashlib.sha256((OUT / 'REBUILD.json').read_bytes()).hexdigest(), flush=True)
    print('classifications', json.dumps(reb['classifications'], sort_keys=True), flush=True)
    print('total seconds', round(time.time() - t0, 1), flush=True)
    sys.exit(0 if all(checks.values()) else 1)


if __name__ == '__main__':
    main()
