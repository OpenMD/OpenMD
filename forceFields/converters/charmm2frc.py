#!/usr/bin/env python3
"""charmm2frc.py -- convert CHARMM-format OPLS-AA/M parameter (+ topology)
files from the Jorgensen group into an OpenMD .frc force field file.

    charmm2frc.py --par par_opls_aam.inp [par_opls_aam_rna-v3.inp ...] \
                  --top top_opls_aam.inp [top_opls_aam_na.inp ...]     \
                  -o OPLS-AAM.frc

What is converted
  MASS (top)    -> BaseAtomTypes (one per element) and AtomTypes (type -> element)
  NONBONDED     -> LennardJonesAtomTypes (epsilon, sigma), plus the Options
                   vdW-14-scale (from the eps14/eps ratio) and
                   electrostatic-14-scale (from e14fac)
  BOND / ANGLE  -> Harmonic bond / bend types (K(x-x0)^2 convention, with
                   Bond/BendForceConstantScaling 2.0 in Options)
  DIHEDRAL      -> `Opls v1 v2 v3` when every term is a standard OPLS Fourier
                   term (n=1,2,3; phases 0,180,0), otherwise `Charmm`
  IMPROPER      -> `ImproperCosine K n delta` inversions.  The central atom is
                   identified from the topology bond graph, or else from the
                   BOND parameters (OPLS CHARMM
                   impropers do not use a consistent atom ordering), and
                   OpenMD matches on (center, unordered satellites).
  ATOM charges  -> ChargeAtomTypes where the charge of a type is the same in
                   every residue; residue-dependent types get 0.0 and must be
                   overridden in molecule definitions (as for gaff2.frc).
"""
import argparse
import re
import sys
from collections import Counter, defaultdict

import omdff as O


# ------------------------------------------------------------- tokenizer
def logical_lines(path):
    """Yield comment-stripped logical lines (handles '-' continuation and
    '*' title lines)."""
    buf = ''
    with open(path, errors='replace') as fh:
        for raw in fh:
            line = raw.split('!')[0].rstrip()
            if not buf and line.lstrip().startswith('*'):
                continue
            if line.endswith('-'):
                buf += line[:-1] + ' '
                continue
            yield (buf + line).strip()
            buf = ''


def is_float(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


# --------------------------------------------------------- topology file
class Residue:
    def __init__(self, kind, name):
        self.kind, self.name = kind, name
        self.atoms = {}     # atom name -> type
        self.bonds = []     # (name, name)
        self.imprs = []     # (n1, n2, n3, n4)


def mass_comments(paths):
    """{type: text after '!'} from the raw MASS lines of the topology files."""
    out = {}
    for path in paths:
        with open(path) as fh:
            for raw in fh:
                body, _, com = raw.partition('!')
                t = body.split()
                if len(t) >= 4 and t[0].upper().startswith('MASS') and com.strip():
                    out.setdefault(t[2], ' '.join(com.split()))
    return out


def parse_top(paths, ff):
    """Return (residues, charge_counter).  Masses/elements go into ff."""
    residues, charges = [], defaultdict(Counter)
    for path in paths:
        cur = None
        for line in logical_lines(path):
            t = line.split()
            if not t:
                continue
            key = t[0].upper()[:4]
            if key == 'MASS' and len(t) >= 4:
                name, mass = t[2], float(t[3])
                el = O.canonical_element(t[4]) if len(t) > 4 else None
                if el is None:
                    el = O.element_from_mass(mass)
                if el is None:
                    ff.warn(f'MASS {name}: cannot determine element')
                    continue
                if name in ff.atomtypes and abs(ff.atomtypes[name].mass - mass) > 1e-4:
                    ff.warn(f'type {name}: mass redefined')
                ff.atomtypes[name] = O.AtomType(name, el, mass)
            elif key in ('RESI', 'PRES'):
                cur = Residue(key, t[1])
                residues.append(cur)
            elif cur is None:
                continue
            elif key == 'ATOM' and len(t) >= 4:
                cur.atoms[t[1]] = t[2]
                charges[t[2]][round(float(t[3]), 6)] += 1
            elif key in ('BOND', 'DOUB', 'TRIP'):
                a = t[1:]
                cur.bonds += [(a[i], a[i + 1]) for i in range(0, len(a) - 1, 2)]
            elif key == 'IMPR':
                a = t[1:]
                cur.imprs += [tuple(a[i:i + 4]) for i in range(0, len(a) - 3, 4)]
    return residues, charges


def _mirror(x, y):
    """Bond (C, +N) in residue i is (-C, N) seen from residue i+1."""
    out = []
    for a, b in ((x, y), (y, x)):
        if b[:1] in '+-' and b[1:] and a[:1] not in '+-':
            out.append((('-' if b[0] == '+' else '+') + a, b[1:]))
    return out


def find_center(res, quad, global_bonds):
    bset = set()
    for a, b in res.bonds:
        bset.add(frozenset((a, b)))
        for m in _mirror(a, b):
            bset.add(frozenset(m))

    def bonded(x, y):
        if frozenset((x, y)) in bset:
            return True
        return frozenset((x.lstrip('+-'), y.lstrip('+-'))) in global_bonds

    for i, c in enumerate(quad):
        if all(bonded(c, o) for k, o in enumerate(quad) if k != i):
            return i
    return None


def type_of(res, name, global_types=None):
    """Atom type of `name` in `res`.  Patches (PRES) and +/- neighbour
    atoms fall back to the commonest type for that atom name among the
    standard residues."""
    bare = name.lstrip('+-')
    t = res.atoms.get(bare)
    if t is None and global_types:
        t = global_types.get(bare)
    return t


# -------------------------------------------------------- parameter file
SECTIONS = {'BOND': 'bond', 'ANGL': 'angle', 'DIHE': 'dihe', 'IMPR': 'impr',
            'NONB': 'nonb', 'NBON': 'nonb', 'HBON': 'skip', 'CMAP': 'cmap',
            'NBFI': 'nbfix', 'END': 'end'}


def parse_par(paths, ff, rep):
    """Returns (impropers, e14fac).  impropers: list of (pattern, terms)."""
    impropers = []
    e14fac = None
    ratio_by_name = {}
    rmin14_mismatch = []
    lj_seen = {}
    for path in paths:
        sec, blk_key, blk_terms, blk_seen = None, None, [], set()

        def flush():
            nonlocal blk_key, blk_terms, blk_seen
            if blk_key is not None:
                ff.set_torsion(*blk_key, blk_terms)
            blk_key, blk_terms, blk_seen = None, [], set()

        for line in logical_lines(path):
            t = line.split()
            if not t:
                continue
            kw = t[0].upper()[:4]
            # A section header is a bare keyword, or one of the keywords that
            # carry options on the same logical line.
            if kw in SECTIONS and (len(t) == 1 or kw in ('NONB', 'NBON', 'HBON',
                                                          'CMAP', 'NBFI')):
                flush()
                sec = SECTIONS[kw]
                if sec == 'nonb':
                    m = re.search(r'e14fac\s+([-\d.]+)', line, re.I)
                    if m:
                        e14fac = float(m.group(1))
                    if not re.search(r'\bgeom', line, re.I):
                        ff.warn('NONBONDED header lacks "geom": geometric '
                                'mixing assumed anyway')
                continue
            if sec == 'bond' and len(t) >= 4:
                ff.add_bond(t[0], t[1], float(t[3]), float(t[2]))
            elif sec == 'angle' and len(t) >= 5:
                if len(t) >= 7 and float(t[5]) != 0.0:
                    ff.ub[O.angle_key(*t[:3])] = (float(t[5]), float(t[6]))
                ff.add_angle(t[0], t[1], t[2], float(t[4]), float(t[3]))
            elif sec == 'dihe' and len(t) >= 7:
                key = O.torsion_key(*t[:4])
                K, n, d = float(t[4]), int(float(t[5])), float(t[6])
                if key != blk_key or n in blk_seen:
                    flush()
                    blk_key = key
                blk_terms.append((K, n, d))
                blk_seen.add(n)
            elif sec == 'impr' and len(t) >= 7:
                if int(float(t[5])) == 0:
                    ff.warn(f'improper {t[:4]}: harmonic form '
                            f'skipped (cgenff2frc.py converts these)')
                    continue
                impropers.append((tuple(t[:4]),
                                  [(float(t[4]), int(float(t[5])), float(t[6]))]))
            elif sec == 'nonb' and len(t) >= 4 and is_float(t[1]) and is_float(t[2]):
                name = t[0]
                eps, rmin2 = abs(float(t[2])), float(t[3])
                sig = 2.0 * rmin2 * O.RMIN_TO_SIGMA
                lj_seen[name] = (eps, sig)
                if len(t) >= 7 and eps > 0:
                    ratio_by_name[name] = round(abs(float(t[5])) / eps, 4)
                    if abs(float(t[6]) - rmin2) > 1e-6:
                        rmin14_mismatch.append(name)
            elif sec == 'nbfix' and len(t) >= 4:
                ff.warn(f'NBFIX {t[0]} {t[1]}: not converted')
            elif sec == 'cmap' and len(t) == 9:
                ff.warn('CMAP %s: not converted' % ' '.join(t[:8]))
        flush()

    for name, (eps, sig) in lj_seen.items():
        if name in ff.atomtypes:
            ff.atomtypes[name].epsilon, ff.atomtypes[name].sigma = eps, sig
        else:
            rep(f'NONBONDED entry for {name} has no MASS line; skipped')
    vdw14 = 0.5
    if ratio_by_name:
        vdw14 = Counter(ratio_by_name.values()).most_common(1)[0][0]
        # Water and ions carry eps14 == eps in the CHARMM files, but they
        # have no intramolecular 1-4 pairs, so a single scale factor is fine.
        quiet = {'OT', 'HT', 'SOD', 'CLA', 'MG'}
        odd = sorted(n for n, r in ratio_by_name.items()
                     if abs(r - vdw14) > 1e-6 and n not in quiet)
        if odd:
            ff.warn(f'eps14/eps differs from {vdw14} for: ' + ' '.join(odd))
    if rmin14_mismatch:
        ff.warn('rmin14 != rmin for: ' + ' '.join(rmin14_mismatch[:10]))
    return impropers, e14fac, vdw14


# ------------------------------------------------------------ impropers
def build_inversions(ff, impropers, residues):
    """Assign a central-atom position to each improper pattern using the
    instances in the topology files, then register OpenMD inversions."""
    exact = {}
    wild = []
    for pat, terms in impropers:
        exact[pat] = terms
        exact.setdefault(pat[::-1], terms)
        if O.WILDCARD in pat:
            wild.append((pat, terms))

    def lookup(tup):
        """-> (pattern, orientation) of best CHARMM match, or None"""
        for orient, tt in ((0, tup), (1, tup[::-1])):
            if tt in exact and O.WILDCARD not in tt:
                pat = tt if orient == 0 else tt[::-1]
                return pat, orient
        best = None
        for pat, _ in wild:
            for orient, p in ((0, pat), (1, pat[::-1])):
                if all(a == O.WILDCARD or a == b for a, b in zip(p, tup)):
                    score = sum(a == O.WILDCARD for a in p)
                    if best is None or score < best[0]:
                        best = (score, pat, orient)
        return (best[1], best[2]) if best else None

    gb = set()
    name_types = defaultdict(Counter)
    for r in residues:
        if r.kind == 'RESI':
            for a, b in r.bonds:
                gb.add(frozenset((a.lstrip('+-'), b.lstrip('+-'))))
            for n, t in r.atoms.items():
                name_types[n][t] += 1
    global_types = {n: c.most_common(1)[0][0] for n, c in name_types.items()}

    seen_pos = defaultdict(Counter)
    unknown_center = 0
    unmatched_inst = Counter()
    for r in residues:
        for quad in r.imprs:
            types = [type_of(r, n, global_types) for n in quad]
            if None in types:
                continue
            ci = find_center(r, quad, gb)
            if ci is None:
                unknown_center += 1
                continue
            hit = lookup(tuple(types))
            if hit is None:
                unmatched_inst[tuple(types)] += 1
                continue
            pat, orient = hit
            pos = ci if orient == 0 else 3 - ci
            seen_pos[pat][pos] += 1

    if unknown_center:
        ff.warn(f'{unknown_center} topology improper(s): central atom could '
                f'not be determined from bonds')
    if unmatched_inst:
        ff.warn(f'{len(unmatched_inst)} improper type tuple(s) in topology '
                f'have no parameters (e.g. {next(iter(unmatched_inst))})')

    # Centre *type* by multiset of the four types, from patterns that were
    # seen in the topology; permutations of the same four types (which the
    # par file lists separately, one per atom ordering) share it.
    center_by_set = {}
    for pat in {p for p in seen_pos}:
        pos = seen_pos[pat].most_common(1)[0][0]
        k = tuple(sorted(pat))
        if center_by_set.setdefault(k, pat[pos]) != pat[pos]:
            ff.warn(f'improper types {k}: more than one central atom type')

    def bonded_center(pat):
        """Position of the only atom whose type has bond parameters with all
        three others, or None."""
        if O.WILDCARD in pat:
            return None
        hits = [i for i in range(4)
                if all(O.bond_key(pat[i], pat[j]) in ff.bonds
                       for j in range(4) if j != i)]
        return hits[0] if len({pat[i] for i in hits}) == 1 else None

    assumed = []
    for pat, terms in impropers:
        # an instance may have matched this pattern read backwards, in which
        # case the center is at the mirrored position
        pos_counter = seen_pos.get(pat) or Counter(
            {3 - i: n for i, n in seen_pos.get(pat[::-1], {}).items()})
        note = ''
        if pos_counter:
            pos = pos_counter.most_common(1)[0][0]
            if len(pos_counter) > 1:
                ff.warn(f'improper {pat}: central atom position varies '
                        f'{dict(pos_counter)}; using {pos}')
        elif tuple(sorted(pat)) in center_by_set:
            ctype = center_by_set[tuple(sorted(pat))]
            pos = pat.index(ctype)
        elif bonded_center(pat) is not None:
            pos = bonded_center(pat)
        else:
            pos = 1
            assumed.append(pat)
            note = 'center position assumed (no matching topology instance)'
        center = pat[pos]
        sats = [p for i, p in enumerate(pat) if i != pos]
        if center == O.WILDCARD:
            ff.warn(f'improper {pat}: wildcard central atom; skipped')
            continue
        ff.set_inversion(center, sats, terms, note)
    if assumed:
        ff.warn(f'{len(assumed)} improper pattern(s) matched no topology '
                f'instance; central atom assumed to be the 2nd atom (OPLS '
                f'CHARMM convention for proteins): '
                + '; '.join(' '.join(p) for p in assumed[:8])
                + (' ...' if len(assumed) > 8 else ''))


# ------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--par', nargs='+', required=True, help='CHARMM parameter file(s)')
    ap.add_argument('--top', nargs='+', required=True,
                    help='CHARMM topology file(s) (masses, elements, charges, '
                         'improper centers)')
    ap.add_argument('-o', '--output', required=True)
    O.add_drop_arg(ap)
    ap.add_argument('--name', default='OPLS-AA/M')
    ap.add_argument('--atp', help='GROMACS atomtypes.atp: source of the atom type '
                                  'descriptions written as comments')
    O.add_water_args(ap)
    ap.add_argument('--keep-orphans', action='store_true',
                    help='keep bonded parameters whose atom types have no MASS line')
    ap.add_argument('--charges', choices=('unique', 'zero'), default='unique',
                    help='"unique": per-type charge where the same in all '
                         'residues, else 0.0 (default); "zero": all 0.0')
    a = ap.parse_args(argv)

    ff = O.ForceField(a.name)
    residues, charges = parse_top(a.top, ff)
    impropers, e14fac, vdw14 = parse_par(a.par, ff, ff.warn)
    build_inversions(ff, impropers, residues)
    if not a.keep_orphans:
        ff.drop_orphans()

    missing_lj = [n for n, t in ff.atomtypes.items() if t.epsilon is None]
    if missing_lj:
        ff.warn('no NONBONDED entry for: ' + ' '.join(missing_lj))

    ncharge_var = 0
    if a.charges == 'unique':
        for typ, cnt in charges.items():
            if typ not in ff.atomtypes:
                continue
            if len(cnt) == 1:
                ff.charges[typ] = (next(iter(cnt)), '')
            else:
                ncharge_var += 1
                lo, hi = min(cnt), max(cnt)
                ff.charges[typ] = (0.0, 'residue-dependent (%d values, %g to %g)'
                                   % (len(cnt), lo, hi))

    if a.atp:
        miss = O.apply_descriptions(ff, O.load_atp(a.atp))
        mc = mass_comments(a.top)
        for n in miss:
            if mc.get(n):
                ff.atomtypes[n].desc = mc[n]
        miss = [n for n in miss if not ff.atomtypes[n].desc]
        if miss:
            ff.warn('no description in atomtypes.atp for: ' + ' '.join(miss))
    if not a.no_water:
        O.add_water(ff, a.water_frc)

    O.default_options(ff, vdw14=vdw14, elec14=e14fac if e14fac is not None else 0.5)
    ff.header = [
        'OPLS-AA/M (Robertson, Tirado-Rives, Jorgensen, JCTC 11, 3499 (2015)),',
        'converted from the CHARMM-format files distributed at',
        'https://jorgensenresearch.com/opls-aa-m (CC BY 4.0) by charmm2frc.py.',
        'Sources: ' + ', '.join(re.sub(r'^[0-9a-f]{8}-', '', p.split('/')[-1]) for p in a.par + a.top),
        '',
        'OPLS requires geometric (sigma and epsilon) mixing and 1-4 scaling of',
        '0.5 for both van der Waals and electrostatics; these are set in Options.',
        'Bond/bend constants are stored in the K(x-x0)^2 convention (hence the',
        '2.0 scaling factors); torsions are Opls (v = 2K) or Charmm.',
        '',
        'ChargeAtomTypes: charges in OPLS-AA depend on the residue.  Types whose',
        'charge is the same in every residue carry it here; the rest are 0.0 and',
        'must be overridden per atom in the molecule definitions (%d types).' % ncharge_var,
        'Water-model types (O_TIP4P, H_TIP4P-Ice, ...) come from Water.frc and carry their own charges.',
    ]
    O.write_frc(ff, a.output, banner='charmm2frc.py', drop_zero_lj=a.drop_zero_lj)
    sys.stderr.write('wrote %s\n' % a.output)
    O.report(ff)


if __name__ == '__main__':
    main()
