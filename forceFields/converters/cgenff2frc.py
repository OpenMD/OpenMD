#!/usr/bin/env python3
"""cgenff2frc.py -- CHARMM General Force Field (CGenFF) .prm + .rtf -> OpenMD .frc

    cgenff2frc.py --par par_all36_cgenff.prm --top top_all36_cgenff.rtf \
                  -o CGenFF.frc

Conventions (see README):
  * Options: DistanceMixingRule Arithmetic (Rmin), EnergyMixingRule Geometric
    (CHARMM / Lorentz-Berthelot), electrostatic-14-scale from e14fac.
  * Bonds / bends: V = K x^2 in CHARMM, so the *ForceConstantScaling is 2.0.
  * Urey-Bradley: ktheta and kub are written as the raw CHARMM K values;
    Bend/BondForceConstantScaling (2.0) is applied to them on reading.
  * Impropers: written as in CHARMM, `A B C D CharmmImproper K psi0`, where
    V = K (psi - psi0)^2 and psi is the dihedral A-B-C-D (A is central).
    OpenMD finds D from the atom types.
  * Per-type 1-4 LJ values (19 CGenFF types) are written as two extra
    columns (epsilon14 sigma14) on LennardJonesAtomTypes lines (--no-lj14
    omits them, so the ordinary values are used for 1-4 pairs).  Keep
    vdW-14-scale at 1.0: CHARMM applies no further LJ scaling.
"""
import argparse
import sys

import omdff as O


# ------------------------------------------------------------- parsing
def _split(line):
    body, _, note = line.partition('!')
    return body.split(), note.strip()


def read_rtf_elements(rtf):
    """MASS lines: MASS idx TYPE mass ELEMENT ! comment."""
    out = {}
    with open(rtf) as fh:
        for line in fh:
            t, _ = _split(line)
            if len(t) >= 4 and t[0] == 'MASS':
                el = O.canonical_element(t[4]) if len(t) >= 5 else None
                out[t[2]] = el
    return out


SECTIONS = ('ATOMS', 'BONDS', 'ANGLES', 'DIHEDRALS', 'IMPROPERS',
            'NONBONDED', 'HBOND', 'NBFIX', 'CMAP', 'END')


def parse_par(path):
    sec = None
    d = {s: [] for s in SECTIONS}
    pending = ''
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip('\n')
            if not line.strip() or line.lstrip().startswith(('!', '*')):
                continue
            t, note = _split(line)
            if not t:
                continue
            if pending:  # continuation of a '-' line
                t = pending + t
                pending = ''
            if t[-1] == '-':
                pending = t[:-1]
                continue
            head = t[0].upper()
            if head in SECTIONS and (len(t) == 1 or head == 'NONBONDED'
                                     or head == 'HBOND'):
                sec = head
                continue
            if head in ('READ', 'CUTNB', 'BOMLEV') or sec is None:
                continue
            d[sec].append((t, note))
    return d


def build(par, rtf, name='CGenFF', lj14=True):
    d = parse_par(par)
    elems = read_rtf_elements(rtf)
    ff = O.ForceField(name)
    O.default_options(ff, vdw14=1.0, elec14=1.0)
    o = ff.options
    o['DistanceMixingRule'] = 'Arithmetic'
    o['EnergyMixingRule'] = 'Geometric'

    # -- masses / elements / descriptions
    for t, note in d['ATOMS']:
        if t[0].upper() != 'MASS':
            continue
        tn, mass = t[2], float(t[3])
        el = elems.get(tn) or O.element_from_mass(mass)
        if el is None:
            ff.warn(f'no element for {tn}')
            continue
        ff.atomtypes[tn] = O.AtomType(tn, el, mass, desc=note)

    # -- nonbonded (Rmin/2 -> sigma, |eps|)
    e14fac = 1.0
    distinct14 = []
    for t, note in d['NONBONDED']:
        tn = t[0]
        if tn not in ff.atomtypes:
            ff.warn(f'NONBONDED type {tn} has no MASS entry; skipped')
            continue
        eps, rmin2 = abs(float(t[2])), float(t[3])
        at = ff.atomtypes[tn]
        at.epsilon = eps
        at.sigma = 2.0 * rmin2 * O.RMIN_TO_SIGMA
        if len(t) >= 7:
            e14, r14 = abs(float(t[5])), float(t[6])
            if abs(e14 - eps) > 1e-9 or abs(r14 - rmin2) > 1e-9:
                distinct14.append((tn, eps, rmin2, e14, r14))
                if lj14:
                    at.epsilon14 = e14
                    at.sigma14 = 2.0 * r14 * O.RMIN_TO_SIGMA
    ff.distinct14 = distinct14
    if distinct14 and not lj14:
        ff.warn('%d type(s) have their own 1-4 LJ values that were NOT '
                'written (--no-lj14; ordinary values used): %s'
                % (len(distinct14), ' '.join(x[0] for x in distinct14)))
    ff.header += [
        'Converted from CGenFF (CHARMM36 general force field) .prm/.rtf.',
        'Mixing: arithmetic sigma, geometric epsilon (CHARMM default).',
        'Atom charges are residue-specific in CGenFF; see ChargeAtomTypes '
        '(zero) and use resi2inc.py to build molecule files with charges.',
        'Impropers are the CHARMM ones, unchanged: A B C D with A central.  OpenMD',
        'finds them from the bonds, so molecules do not have to list them.',
    ]

    # -- bonds
    for t, note in d['BONDS']:
        ff.add_bond(t[0], t[1], float(t[3]), float(t[2]), note)

    # -- angles (+ Urey-Bradley)
    for t, note in d['ANGLES']:
        K, th0 = float(t[3]), float(t[4])
        ff.add_angle(t[0], t[1], t[2], th0, K, note)
        if len(t) >= 7 and float(t[5]) != 0.0:
            ff.ub[O.angle_key(t[0], t[1], t[2])] = (float(t[5]), float(t[6]))

    # -- dihedrals: consecutive lines with the same four types are one set
    group, last = [], None

    def flush():
        if last is not None:
            ff.set_torsion(*last, group[:])
    for t, note in d['DIHEDRALS']:
        key = tuple(t[:4])
        term = (float(t[4]), int(float(t[5])), float(t[6]))
        if key != last:
            flush()
            group, last = [], key
        group.append(term)
    flush()

    # -- impropers
    for t, note in d['IMPROPERS']:
        types = tuple(t[:4])
        if O.WILDCARD in types:
            ff.warn('improper with wildcard skipped: ' + ' '.join(types))
            continue
        if int(float(t[5])) != 0:
            ff.warn('periodic improper skipped: ' + ' '.join(types))
            continue
        A, B, C, D = types
        ff.set_inversion(A, (B, C, D),
                         O.CharmmImproper(float(t[4]), float(t[6]), (B, C, D)),
                         note)
    for sec in ('NBFIX', 'CMAP'):
        if d[sec]:
            ff.warn('%d %s line(s) not converted' % (len(d[sec]), sec))
    ff.drop_orphans()
    return ff, e14fac


# ------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--par', required=True)
    ap.add_argument('--top', required=True)
    ap.add_argument('-o', '--output', required=True)
    O.add_drop_arg(ap)
    O.add_water_args(ap)
    ap.add_argument('--no-lj14', action='store_true',
                    help='do not write per-type 1-4 LJ columns (ordinary '
                         'LJ values are then used for 1-4 pairs)')
    ap.add_argument('--name', default='CGenFF')
    a = ap.parse_args()
    ff, _ = build(a.par, a.top, a.name, lj14=not a.no_lj14)
    if not a.no_water:
        O.add_water(ff, a.water_frc)
    O.write_frc(ff, a.output, banner='cgenff2frc.py', drop_zero_lj=a.drop_zero_lj)
    O.report(ff)
    sys.stderr.write('  Urey-Bradley angles: %d\n' % len(ff.ub))


if __name__ == '__main__':
    main()
