#!/usr/bin/env python3
"""gaff2dat2frc.py -- AmberTools gaff2.dat -> OpenMD .frc

    gaff2dat2frc.py --dat $AMBERHOME/dat/leap/parm/gaff2.dat -o Gaff2.frc

Conventions
  * Mixing: arithmetic R*, geometric epsilon (AMBER); 1-4 scales are
    1/SCNB = 0.5 (vdW) and 1/SCEE = 1/1.2 (electrostatic).
  * Bonds/bends: V = K x^2 in AMBER, hence Bond/BendForceConstantScaling 2.0.
  * LJ: R* -> sigma = 2 R* 2^(-1/6); epsilon unchanged.
  * Torsions: AMBER's V = (PK/IDIVF)(1 + cos(PN phi - PHASE)).  IDIVF is the
    factor by which the barrier is divided; it is mostly used with wildcard
    (X-a-b-X) entries (PK is the total barrier about the a-b bond and each of
    the IDIVF dihedrals sharing it gets PK/IDIVF) but gaff2.dat 2.2.30 also
    has explicit four-type entries with IDIVF != 1.  The .frc stores PK/IDIVF.
    Reference: AMBER file-format documentation, "Force field parameter file
    specification" (https://ambermd.org/FileFormats.php): IDIVF "The factor
    by which the torsional barrier is divided"; the torsional potential is
    (PK/IDIVF)*(1 + cos(PN*phi - PHASE)).
  * Impropers: AMBER V = PK (1 + cos(2 phi - 180)) = 2 PK sin^2(phi).
    OpenMD's AmberImproper implements V = v2 sin^2(phi)
    (= v2/2 (1 - cos 2 phi)), so v2 = 2 PK (--improper-scale, default 2).
    The central atom is the THIRD atom in AMBER and FIRST in OpenMD.
  * Every atom type's base type is its element, so OpenMD's exact-then-
    wildcard lookup matches AMBER's (no fallback to a related atom type).
"""
import argparse
import re
import sys
import datetime
from collections import OrderedDict

import omdff as O

DOC_URL = 'https://ambermd.org/FileFormats.php'


def num(s):
    try:
        return float(s)
    except ValueError:
        return None


SPECIAL_ELEMENT = {'Cl': 'Cl', 'cl': 'Cl', 'Br': 'Br', 'br': 'Br',
                   'C0': 'Ca', 'MG': 'Mg', 'CU': 'Cu', 'FE': 'Fe',
                   'Zn': 'Zn', 'EP': 'EP', 'ep': 'EP', 'XC': 'C'}


RENAMED = {}      # renamed type -> element (see rename_collisions)
RESERVED_BASE = {'O', 'H', 'D', 'EP', 'LP'}      # base names used by Water.frc


def element_of(t):
    """AMBER/GAFF type name -> element.  Exact-case special names first
    (Amber 'CI' is carbon, 'Cl' chlorine; 'C0' is calcium)."""
    if t in RENAMED:
        return RENAMED[t]
    if t in SPECIAL_ELEMENT:
        return SPECIAL_ELEMENT[t]
    return t[0].upper()


def rename_collisions(d):
    """OpenMD keeps BaseAtomTypes and AtomTypes in one namespace and
    ignores an atom type whose name equals a base type, so e.g. Amber 'C',
    'H', 'O', 'N' (and the water base O/H) would corrupt the base types.
    Append '_' to any atom type named like a base type (element symbol)."""
    bases = {element_of(t) for t in d['atoms']} | RESERVED_BASE
    ren = {t: t + '_' for t in d['atoms'] if t in bases}
    if not ren:
        return
    for t, n in ren.items():
        RENAMED[n] = element_of(t)
    f = lambda x: ren.get(x, x)
    d['atoms'] = OrderedDict((f(k), v) for k, v in d['atoms'].items())
    d['lj'] = {f(k): v for k, v in d['lj'].items()}
    for key in ('bonds', 'angles', 'tors', 'imps'):
        d[key] = OrderedDict((tuple(f(x) for x in k), v)
                             for k, v in d[key].items())
    d['equiv'] = [[f(x) for x in g] for g in d['equiv']]
    d['warnings'].append('atom types renamed to avoid base-type name clash: '
                         + ', '.join('%s->%s' % kv for kv in sorted(ren.items())))


def drop_extra_points(d):
    """Remove Amber's 'EP' lone-pair virtual site and every term using it.
    It is a massless site placed by frame definitions; OpenMD cannot move a
    massless atom with bond/angle springs, and the name would clash with
    the EP base type used by the water models."""
    eps = {t for t in d['atoms'] if t == 'EP'}
    if not eps:
        return
    n = {}
    for key in ('bonds', 'angles', 'tors', 'imps'):
        bad = [k for k in d[key] if any(x in eps for x in k)]
        for k in bad:
            del d[key][k]
        n[key] = len(bad)
    for t in eps:
        del d['atoms'][t]
        d['lj'].pop(t, None)
    d['equiv'] = [[x for x in g if x not in eps] for g in d['equiv']]
    d['ep_dropped'] = n


def parse_dat(path, keep_ep=False):
    L = open(path).read().splitlines()
    d = dict(title=L[0].strip(), atoms=OrderedDict(), bonds=OrderedDict(),
             angles=OrderedDict(), tors=OrderedDict(), imps=OrderedDict(),
             lj={}, equiv=[], warnings=[])
    state = 'atoms'
    cur = None            # key of a multi-term torsion awaiting terms
    for ln in L[1:]:
        s = ln.rstrip()
        if not s.strip():
            if state == 'atoms' and d['atoms']:
                state = 'body'
            continue
        if s.startswith('MOD4'):
            state = 'lj'
            continue
        if s.strip() == 'END':
            break
        t = s.split()
        if state == 'lj':
            if len(t) >= 3 and num(t[1]) is not None:
                d['lj'][t[0]] = (float(t[1]), float(t[2]))
            continue
        if state == 'atoms':
            if len(t) >= 2 and num(t[1]) is not None:
                rest = t[2:]
                if rest and num(rest[0]) is not None:   # polarizability
                    rest = rest[1:]
                d['atoms'][t[0]] = (float(t[1]),
                                    ' '.join(x for x in rest if x != '!'))
            continue
        if len(s) < 5 or s[2] != '-':
            # LJ equivalence group (after the parameter sections): the first
            # type's MOD4 entry is shared by the others
            if (d['bonds'] and t and len(t) > 1
                    and all(x in d['atoms'] for x in t)):
                d['equiv'].append(t)
            continue
        if len(s) > 11 and s[5] == '-' and s[8] == '-':
            ty = tuple(x.strip() for x in (s[0:2], s[3:5], s[6:8], s[9:11]))
            rest = s[11:].split()
            nums = []
            for x in rest[:4]:
                v = num(x)
                if v is None:
                    break
                nums.append(v)
            comment = ' '.join(rest[len(nums):])
            if len(nums) == 4:               # dihedral: IDIVF PK PHASE PN
                idiv, pk, ph, pn = nums
                if cur != ty or cur is None:
                    if ty in d['tors']:
                        d['warnings'].append('torsion %s redefined' % (ty,))
                    d['tors'][ty] = []
                d['tors'][ty].append(dict(idivf=idiv, pk=pk, phase=ph,
                                          pn=int(round(abs(pn))), note=comment))
                cur = ty if pn < 0 else None
            elif len(nums) == 3:             # improper: PK PHASE PN
                d['imps'][ty] = dict(pk=nums[0], phase=nums[1],
                                     pn=int(round(abs(nums[2]))), note=comment)
        elif s[5] == '-':
            ty = tuple(x.strip() for x in (s[0:2], s[3:5], s[6:8]))
            r = s[8:].split()
            d['angles'][ty] = (float(r[1]), float(r[0]), ' '.join(r[2:]))
        else:
            ty = tuple(x.strip() for x in (s[0:2], s[3:5]))
            r = s[5:].split()
            d['bonds'][ty] = (float(r[1]), float(r[0]), ' '.join(r[2:]))
    for grp in d['equiv']:
        rep = grp[0]
        if rep not in d['lj']:
            d['warnings'].append('equivalence %s: representative has no LJ' % rep)
            continue
        for t in grp[1:]:
            d['lj'].setdefault(t, d['lj'][rep])
    if not keep_ep:
        drop_extra_points(d)
    rename_collisions(d)
    known = set(d['atoms']) | {'X'}
    for key in ('bonds', 'angles', 'tors', 'imps'):
        for ty in list(d[key]):
            if any(x not in known for x in ty):
                d['warnings'].append('%s %s dropped: undefined atom type'
                                     % (key[:-1] if key != 'tors' else 'torsion',
                                        '-'.join(ty)))
                del d[key][ty]
    return d


def build_text(d, name, imp_scale, scee, scnb, src, drop_zero_lj=False,
               water=()):
    w = []
    out = w.append
    out('// OpenMD force field file: %s' % name)
    out('// Generated %s by gaff2dat2frc.py from %s' % (
        datetime.date.today().isoformat(), src))
    out('// Source: %s' % d['title'])
    for line in (
        '',
        'Conversion notes',
        '1) LJ: R* and epsilon in the dat file -> sigma = 2 R* 2^(-1/6) and epsilon.',
        '   Types listed on equivalence lines share the first type\'s LJ; R* = 0 is',
        '   written as sigma ~ 0.0002 (zero-epsilon hydrogens, as in the older Amber.frc).',
        '2) AtomTypes carry default charge 0; charges come from molecule files.',
        '3) Every AtomType has its element as base type (no fallback to a',
        '   related GAFF type), so OpenMD\'s exact-then-wildcard torsion lookup',
        '   follows the same precedence as AMBER.',
        '4) TORSIONS - IDIVF.  In gaff2.dat each torsion line is',
        '       a-b-c-d  IDIVF  PK  PHASE  PN',
        '   with energy  (PK/IDIVF) * (1 + cos(PN*phi - PHASE)).  IDIVF is "the',
        '   factor by which the torsional barrier is divided" (AMBER file',
        '   formats, "Force field parameter file specification",',
        '   %s).' % DOC_URL,
        '   IDIVF != 1 is mostly used with wildcard entries X-b-c-X (PK is the',
        '   total barrier about the b-c bond; IDIVF the number of dihedrals',
        '   expected to share it) but also appears on explicit four-type entries',
        '   in gaff2.dat 2.2.30.  The Kchi values in TorsionTypes below are',
        '   ALREADY PK/IDIVF; lines where this matters are annotated "IDIVF=n".',
        '   (Note that an earlier version of OpenMD\'s Amber force files wrote',
        '   PK and ignored IDIVF, making these torsions IDIVF times too strong.)',
        '5) Multi-line AMBER torsions (negative PN continuation) are combined',
        '   into one Charmm line.',
        '6) INVERSIONS: AMBER lists the central atom third; OpenMD lists it first.',
        '   AMBER improper energy  PK (1 + cos(2 phi - 180)) = 2 PK sin^2(phi);',
        '   OpenMD AmberImproper energy  v2 sin^2(phi)  (v2/2 (1 - cos 2 phi)),',
        '   so v2 = %g x PK is written.' % imp_scale,
        '7) CMAP and other terms stored outside the .dat file are not represented.',
        '8) Bonds/bends: V = K x^2 in AMBER; Bond/BendForceConstantScaling 2.0',
        '   gives OpenMD\'s 1/2 k x^2 the same energy.',
        '9) 1-4 scaling: vdW 1/SCNB = %s, electrostatic 1/SCEE = %s.' % (
            O.fmt(1.0 / scnb, 6), O.fmt(1.0 / scee, 6)),
        *(('10) The AMBER extra point EP (lone-pair virtual site on sp2 N/O/S) is',
           '   NOT included: it is massless and positioned by frame definitions,',
           '   which OpenMD cannot reproduce with bond/angle terms, and its name',
           '   would clash with the EP base type of the water models.  Dropped',
           '   with it: %(bonds)d bond, %(angles)d angle and %(tors)d torsion/'
           '%(imps)d improper terms.' % d["ep_dropped"],
           '   (--keep-ep keeps them.)',)
          if d.get('ep_dropped') else ()),
        ''):
        out('// ' + line if line else '//')
    out('')
    out('begin Options')
    for k, v in (('Name', name),
                 ('DistanceMixingRule', 'Arithmetic'),
                 ('EnergyMixingRule', 'Geometric'),
                 ('vdW-14-scale', O.fmt(1.0 / scnb, 6)),
                 ('electrostatic-14-scale', O.fmt(1.0 / scee, 9)),
                 ('BondForceConstantScaling', '2.0'),
                 ('BendForceConstantScaling', '2.0')):
        out('\t%-28s%s' % (k, v))
    out('end Options')
    out('')

    # base atom types
    elmass = OrderedDict()
    for t, (m, _) in d['atoms'].items():
        el = element_of(t)
        if el not in O.ELEMENT_Z and el != 'EP':
            d['warnings'].append('unknown element for type %s' % t)
        elmass.setdefault(el, set()).add(m)
    out('begin BaseAtomTypes')
    out('//name\tmass (amu)')
    for el in sorted(elmass, key=lambda e: O.ELEMENT_Z.get(e, 99)):
        ms = sorted(elmass[el])
        if len(ms) > 1:
            d['warnings'].append('element %s has several masses %s' % (el, ms))
        out('%s\t%s' % (el, O.fmt(ms[0], 5)))
    # base types needed only by water models (D, EP, LP; O/H already there)
    wbase = OrderedDict()
    for wt in water:
        if wt.element not in elmass and wt.element not in wbase:
            wbase[wt.element] = wt.mass
    for el, m in wbase.items():
        out('%s\t%s' % (el, O.fmt(m, 5)))
    out('end BaseAtomTypes')
    out('')
    names = sorted(d['atoms'], key=lambda n: (
        O.ELEMENT_Z.get(element_of(n), 99), O.natural_key(n)))
    out('begin AtomTypes')
    out('//name\tbaseatomtype')
    for n in names:
        desc = d['atoms'][n][1]
        out('%s\t%s%s' % (n, element_of(n), ('\t\t# ' + desc) if desc else ''))
    wnew = [wt for wt in water if wt.name not in d['atoms']]
    for wt in water:
        if wt.name in d['atoms']:
            d['warnings'].append('water type %s already defined by the force '
                                 'field; kept' % wt.name)
    if wnew:
        out('// ---- water models (Water.frc) ----')
    for wt in wnew:
        out('%s\t%s%s' % (wt.name, wt.parent,
                          ('\t\t# ' + wt.desc) if wt.desc else ''))
    out('end AtomTypes')
    out('')
    out('begin ChargeAtomTypes')
    out('//name\tcharge (all zero; charges are set in molecule files)')
    for n in names:
        out('%s\t0.0' % n)
    if wnew:
        out('// ---- water models (Water.frc) ----')
    for wt in wnew:
        if wt.charge is not None:       # neutral sites: no line, as in Water.frc
            out('%s\t%s' % (wt.name, O.fmt(wt.charge, 12)))
    out('end ChargeAtomTypes')
    out('')
    out('begin LennardJonesAtomTypes')
    out('//name\tepsilon(kcal/mol)\tsigma(Angstroms)')
    dropped = []
    for n in names:
        if n not in d['lj']:
            d['warnings'].append('type %s has no MOD4 (LJ) entry' % n)
            continue
        rs, eps = d['lj'][n]
        rs = max(rs, 0.0001)   # R*=0 (e.g. Amber HO): tiny sigma, as in Amber.frc
        if drop_zero_lj and O.is_zero_lj(eps, 2 * rs * O.RMIN_TO_SIGMA):
            dropped.append(n)
            continue
        out('%s\t%s\t%s' % (n, O.fmt(eps, 4), O.fmt(2 * rs * O.RMIN_TO_SIGMA, 6)))
    wlj = [wt for wt in wnew if wt.epsilon is not None]
    if wlj:
        out('// ---- water models (Water.frc) ----')
    for wt in wlj:
        out('%s\t%s\t%s' % (wt.name, O.fmt(wt.epsilon, 10), O.fmt(wt.sigma, 10)))
    if dropped:
        out('// Omitted (epsilon = 0, sigma ~ 0; no LJ interaction): ' + ' '.join(dropped))
        if any(element_of(n) == 'EP' for n in dropped):
            d['warnings'].append('--drop-zero-lj removed extra-point type EP; the '
                                 'hydrodynamics ShapeBuilder cannot build a shape for it')
    out('end LennardJonesAtomTypes')
    out('')

    def skey(ty):
        return [O.natural_key(x) for x in ty]
    out('begin BondTypes')
    out('//Atom1\tAtom2\tHarmonic\tb0 (A)\tK (kcal/mol/A^2; V=K(r-b0)^2)')
    for ty in sorted(d['bonds'], key=skey):
        r0, K, note = d['bonds'][ty]
        out('%s\t%s\tHarmonic\t%s\t%s\t# %s' % (ty[0], ty[1], O.fmt(r0, 4),
                                                 O.fmt(K, 2), note))
    out('end BondTypes')
    out('')
    out('begin BendTypes')
    out('//Atom1\tAtom2\tAtom3\tHarmonic\ttheta0 (deg)\tK (kcal/mol/rad^2; '
        'V=K(theta-theta0)^2)')
    for ty in sorted(d['angles'], key=skey):
        th, K, note = d['angles'][ty]
        out('%s\t%s\t%s\tHarmonic\t%s\t%s\t# %s' % (ty + (O.fmt(th, 3),
                                                          O.fmt(K, 2), note)))
    out('end BendTypes')
    out('')
    out('begin TorsionTypes')
    out('//Atom1\tAtom2\tAtom3\tAtom4\tCharmm\tKchi=PK/IDIVF\tn\tdelta  [...]')
    nid = 0
    # fewest wildcards first, so that file order never prefers a more
    # general entry to a more specific one
    for ty in sorted(d['tors'], key=lambda t: (t.count('X'), skey(t))):
        terms = d['tors'][ty]
        body = '\t'.join('%s\t%d\t%s' % (O.fmt(t['pk'] / t['idivf'], 6),
                                        t['pn'], O.fmt(t['phase'], 3))
                         for t in terms)
        notes = []
        div = [t for t in terms if t['idivf'] != 1.0]
        if div:
            nid += 1
            notes.append('IDIVF=%s: Kchi = PK/IDIVF, PK=%s' % (
                '/'.join(O.fmt(t['idivf'], 1) for t in terms),
                '/'.join(O.fmt(t['pk'], 4) for t in terms)))
        n0 = ' '.join(dict.fromkeys(t['note'] for t in terms if t['note']))
        if n0:
            notes.append(n0)
        out('%s\t%s\t%s\t%s\tCharmm\t%s%s' % (ty + (body,
            ('\t# ' + '; '.join(notes)) if notes else '')))
    out('end TorsionTypes')
    out('')
    out('begin InversionTypes')
    out('//Center\tSat1\tSat2\tSat3\tAmberImproper v2 (= %g x PK)' % imp_scale)
    for ty in sorted(d['imps'], key=lambda t: (
            t.count('X'), skey((t[2], t[0], t[1], t[3])))):
        rec = d['imps'][ty]
        if rec['pn'] != 2 or abs((rec['phase'] % 360) - 180) > 1e-6:
            d['warnings'].append('improper %s is not PN=2/phase=180' % (ty,))
        a, b, c, e = ty
        out('%s\t%s\t%s\t%s\tAmberImproper\t%s\t# PK=%s; %s' % (
            c, a, b, e, O.fmt(imp_scale * rec['pk'], 4),
            O.fmt(rec['pk'], 4), rec['note']))
    out('end InversionTypes')
    d['n_idivf'] = nid
    return '\n'.join(w) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dat', required=True)
    ap.add_argument('-o', '--output', required=True)
    ap.add_argument('--name', default='Gaff2')
    ap.add_argument('--improper-scale', type=float, default=2.0,
                    help='AmberImproper v2 = scale * PK (default 2; see docstring)')
    O.add_drop_arg(ap)
    O.add_water_args(ap)
    ap.add_argument('--keep-ep', action='store_true',
                    help="keep Amber's massless EP lone-pair type and its terms")
    ap.add_argument('--scee', type=float, default=1.2)
    ap.add_argument('--scnb', type=float, default=2.0)
    a = ap.parse_args()
    d = parse_dat(a.dat, a.keep_ep)
    txt = build_text(d, a.name, a.improper_scale, a.scee, a.scnb,
                     re.sub(r'^[0-9a-f]{8}-', '', a.dat.split('/')[-1]), a.drop_zero_lj,
                     water=[] if a.no_water else O.load_water(a.water_frc))
    open(a.output, 'w').write(txt)
    sys.stderr.write(
        '  atom types %d, LJ %d, bonds %d, angles %d, torsions %d '
        '(%d with IDIVF != 1), impropers %d\n' % (
            len(d['atoms']), len(d['lj']), len(d['bonds']), len(d['angles']),
            len(d['tors']), d['n_idivf'], len(d['imps'])))
    for m in sorted(set(d['warnings'])):
        sys.stderr.write('  warning: %s\n' % m)


if __name__ == '__main__':
    main()
