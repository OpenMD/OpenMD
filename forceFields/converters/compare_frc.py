#!/usr/bin/env python3
"""Compare two OpenMD .frc files produced by the converters.

Compares atom types (element, mass, LJ), bonds, angles, torsions (as
energy curves, so Opls vs Charmm spellings compare equal) and inversions
(as energy curves).  Prints differences above tolerance and the sets of
keys present in only one file.
"""
import argparse
import itertools
import math
import re
import sys
from collections import OrderedDict

import omdff as O


def sections(path):
    sec, out = None, OrderedDict()
    with open(path) as fh:
        for raw in fh:
            line = re.split(r'//|#', raw)[0].strip()
            if not line:
                continue
            m = re.match(r'begin\s+(\w+)', line, re.I)
            if m:
                sec = m.group(1)
                out[sec] = []
                continue
            if re.match(r'end\s+\w+', line, re.I):
                sec = None
                continue
            if sec:
                out[sec].append(line.split())
    return out


def torsion_terms(t):
    """fields after the 4 types -> [(K, n, delta)]"""
    form, p = t[0].lower(), [float(x) for x in t[1:]]
    if form == 'opls':
        return [(p[0] / 2, 1, 0.0), (p[1] / 2, 2, 180.0), (p[2] / 2, 3, 0.0)]
    if form == 'charmm':
        return [(p[i], int(p[i + 1]), p[i + 2]) for i in range(0, len(p), 3)]
    return None


def curve(terms, step=15):
    return [O.torsion_value(terms, a) for a in range(0, 360, step)]


def load(path):
    s = sections(path)
    d = {}
    d['opts'] = {r[0].lower(): r[1] for r in s.get('Options', []) if len(r) > 1}
    d['base'] = {r[0]: float(r[1]) for r in s.get('BaseAtomTypes', [])}
    d['atom'] = {r[0]: r[1] for r in s.get('AtomTypes', [])}
    d['lj'] = {r[0]: (float(r[1]), float(r[2]))
               for r in s.get('LennardJonesAtomTypes', [])}
    d['bond'] = {O.bond_key(r[0], r[1]): (float(r[3]), float(r[4]))
                 for r in s.get('BondTypes', [])}
    d['bend'] = {O.angle_key(*r[:3]): (float(r[4]), float(r[5]))
                 for r in s.get('BendTypes', [])}
    tor = {}
    for r in s.get('TorsionTypes', []):
        tt = torsion_terms(r[4:])
        if tt is not None:
            tor[O.torsion_key(*r[:4])] = tt
    d['tors'] = tor
    inv = {}
    for r in s.get('InversionTypes', []):
        p, terms = [float(x) for x in r[5:]], None
        if r[4] == 'ImproperCosine':
            terms = [(p[i], int(p[i + 1]), p[i + 2]) for i in range(0, len(p), 3)]
        elif r[4] == 'AmberImproper':
            terms = [(p[0] / 2, 2, 180.0)]
        elif r[4] == 'Harmonic':
            terms = O.HarmonicInversion(p[0], p[1])
        elif r[4] == 'CharmmImproper':
            terms = O.CharmmImproper(p[0], p[1], tuple(r[1:4]))
        if terms is not None:
            inv[O.inversion_key(r[0], r[1:4])] = terms
    d['inv'] = inv
    return d


def candidates(d, t):
    """(name, wildcards, depth): the type, its base types, and X, as OpenMD
    tries them"""
    out, depth = [], 0
    while t is not None and depth < 20:
        out.append((t, 0, depth))
        t, depth = d['atom'].get(t), depth + 1
    return out + [(O.WILDCARD, 1, 0)]


def lookup(d, kind, types):
    """The entry OpenMD uses for these atom types, or None.  kind is 'bond',
    'bend', 'tors' or 'inv' (central atom first).  Same ranking as the
    get*Type functions in ForceField.cpp, except that ties are not broken by
    file order."""
    key = {'bond': O.bond_key, 'bend': O.angle_key, 'tors': O.torsion_key,
           'inv': lambda c, *s: O.inversion_key(c, s)}[kind]
    # positions that are compared first, then the others
    first, rest = {'bond': ((), (0, 1)), 'bend': ((1,), (0, 2)),
                   'tors': ((1, 2), (0, 3)), 'inv': ((0,), (1, 2, 3))}[kind]
    if key(*types) in d[kind]:
        return d[kind][key(*types)]
    best = None
    for c in itertools.product(*[candidates(d, t) for t in types]):
        if kind == 'inv' and c[0][1]:
            continue                    # the central atom must be named
        hit = d[kind].get(key(*[x[0] for x in c]))
        if hit is None:
            continue
        score = (sum(c[i][1] for i in first), sum(c[i][2] for i in first),
                 sum(c[i][1] for i in rest), sum(c[i][2] for i in rest))
        if best is None or score < best[0]:
            best = (score, hit)
    return best[1] if best else None


def diff_maps(name, a, b, same, out):
    ka, kb = set(a), set(b)
    nd = 0
    for k in sorted(ka & kb, key=str):
        if not same(a[k], b[k]):
            nd += 1
            if nd <= out:
                print(f'  {name} {k}: {a[k]} != {b[k]}')
    print(f'{name}: {len(ka & kb)} common, {nd} differ, '
          f'{len(ka - kb)} only in A, {len(kb - ka)} only in B')
    for lab, ks in (('A', ka - kb), ('B', kb - ka)):
        if ks:
            ex = sorted(ks, key=str)[:6]
            print(f'    only {lab}: {ex}{" ..." if len(ks) > 6 else ""}')
    return nd


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('a')
    ap.add_argument('b')
    ap.add_argument('--tol', type=float, default=2e-3,
                    help='relative tolerance for parameters (default 2e-3, '
                         'GROMACS RB values carry 3 decimals)')
    ap.add_argument('--abs', type=float, default=2e-3, dest='atol',
                    help='absolute tolerance in kcal/mol for torsion curves')
    ap.add_argument('--show', type=int, default=8)
    a = ap.parse_args(argv)
    A, B = load(a.a), load(a.b)

    def close(x, y):
        return all(abs(p - q) <= a.tol * max(abs(p), abs(q), 1e-9) + 1e-6
                   for p, q in zip(x, y))

    print('Options A:', A['opts'])
    print('Options B:', B['opts'])
    nd = 0
    nd += diff_maps('LJ (eps, sigma)', A['lj'], B['lj'], close, a.show)
    nd += diff_maps('bonds', A['bond'], B['bond'], close, a.show)
    nd += diff_maps('bends', A['bend'], B['bend'], close, a.show)

    def same_curve(x, y):
        return max(abs(p - q) for p, q in zip(curve(x), curve(y))) <= a.atol
    nd += diff_maps('torsions', A['tors'], B['tors'], same_curve, a.show)
    nd += diff_maps('inversions', A['inv'], B['inv'], same_curve, a.show)
    return 1 if nd else 0


if __name__ == '__main__':
    sys.exit(main())
