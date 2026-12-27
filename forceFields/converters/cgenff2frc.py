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
  * Impropers: CHARMM harmonic psi (first atom central) -> OpenMD
    `Harmonic d0 180.0` with d0 = 2 K g^2 (per rad^2, written per deg^2), or
    (--improper-form cosine) ImproperCosine K' [1 + cos(2 phi - 180)] with
    K' = K g^2 / 2.  In both,
    g = d(psi_CHARMM)/d(phi_OpenMD) near planarity, computed numerically from
    the equilibrium geometry.  The .frc is valid for the satellite order
    (B, D, C) of a CHARMM improper (A; B C D); resi2inc.py writes that order.
  * Per-type 1-4 LJ values (19 CGenFF types) are written as two extra
    columns (epsilon14 sigma14) on LennardJonesAtomTypes lines (--no-lj14
    omits them, so the ordinary values are used for 1-4 pairs).  Keep
    vdW-14-scale at 1.0: CHARMM applies no further LJ scaling.
"""
import argparse
import math
import re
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


def build(par, rtf, name='CGenFF', lj14=True, improper_form='harmonic'):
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
        'Impropers: for a CHARMM improper A B C D, write inversion { center(A);',
        'satellites(B, D, C); } in the molecule (resi2inc.py does this).  The constants',
        'were worked out for that order; an inversion that is not listed takes its',
        'satellites in order of atom index, which gives a slightly different energy.',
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
    improper_raw = []
    for t, note in d['IMPROPERS']:
        types = tuple(t[:4])
        if O.WILDCARD in types:
            ff.warn('improper with wildcard skipped: ' + ' '.join(types))
            continue
        improper_raw.append((types, float(t[4]), note))
    convert_impropers(ff, improper_raw, improper_form)
    for sec in ('NBFIX', 'CMAP'):
        if d[sec]:
            ff.warn('%d %s line(s) not converted' % (len(d[sec]), sec))
    ff.drop_orphans()
    return ff, e14fac


# --------------------------------------------------------- impropers
def _unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def _sub(a, b):
    return [x - y for x, y in zip(a, b)]


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def dihedral(p1, p2, p3, p4):
    """Signed dihedral p1-p2-p3-p4 in degrees (IUPAC)."""
    b1, b2, b3 = _sub(p2, p1), _sub(p3, p2), _sub(p4, p3)
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    m = _cross(n1, _unit(b2))
    return math.degrees(math.atan2(_dot(m, n2), _dot(n1, n2)))


def geometry_factor(rB, rC, rD, tBC, tBD, tCD, d=0.02):
    """g = d psi_CHARMM(A,B,C,D) / d phi_OpenMD(center; B, D about axis A-C)
    for a planar centre A at the origin with satellites at distances r and
    in-plane angles t (deg).  Out-of-plane distortion by moving A along z."""
    s = 360.0 / (tBC + tBD + tCD)
    tBC, tBD = tBC * s, tBD * s
    B = [rB, 0.0, 0.0]
    C = [rC * math.cos(math.radians(tBC)), rC * math.sin(math.radians(tBC)), 0]
    D = [rD * math.cos(math.radians(-tBD)), rD * math.sin(math.radians(-tBD)), 0]
    A = [0.0, 0.0, d]
    psi = dihedral(A, B, C, D)
    # OpenMD: dihedral B-A-C-D about A-C; only its distance from 180 matters
    phi = abs(dihedral(B, A, C, D))
    dev = 180.0 - phi
    psi = abs(psi)
    if psi > 90:
        psi = 180.0 - psi
    return psi / dev if dev > 1e-9 else float('nan')


def convert_impropers(ff, raw, form='harmonic'):
    for (A, B, C, D), K, note in raw:
        def bl(x, y):
            v = ff.bonds.get(O.bond_key(x, y))
            if v is None:
                ff.warn(f'improper {A} {B} {C} {D}: no bond {x}-{y}; '
                        f'using 1.5 A')
                return 1.5
            return v[0]

        def an(x, y, z):
            v = ff.angles.get(O.angle_key(x, y, z))
            if v is None:
                ff.warn(f'improper {A} {B} {C} {D}: no angle {x}-{y}-{z}; '
                        f'using 120')
                return 120.0
            return v[0]
        g = geometry_factor(bl(A, B), bl(A, C), bl(A, D),
                            an(B, A, C), an(B, A, D), an(C, A, D))
        note = ('CHARMM K=%g g=%.3f; satellites (B,D,C)=%s %s %s'
                % (K, g, B, D, C))
        if form == 'harmonic':
            # V = K psi^2, psi = g (180 - phi)  ->  d0 = 2 K g^2 per rad^2
            d0 = 2.0 * K * g * g * (math.pi / 180.0) ** 2
            ff.set_inversion(A, (B, C, D), O.HarmonicInversion(d0, 180.0),
                             note=note)
        else:
            Kp = K * g * g / 2.0
            ff.set_inversion(A, (B, C, D), [(Kp, 2, 180.0)], note=note)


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
    ap.add_argument('--improper-form', choices=('harmonic', 'cosine'),
                    default='harmonic',
                    help='OpenMD form for CHARMM impropers: Harmonic (default; '
                         'tracks CHARMM K psi^2 at large distortion) or '
                         'ImproperCosine (bounded sin^2 form)')
    a = ap.parse_args()
    ff, _ = build(a.par, a.top, a.name, lj14=not a.no_lj14,
                  improper_form=a.improper_form)
    if not a.no_water:
        O.add_water(ff, a.water_frc)
    O.write_frc(ff, a.output, banner='cgenff2frc.py', drop_zero_lj=a.drop_zero_lj)
    O.report(ff)
    sys.stderr.write('  Urey-Bradley angles: %d\n' % len(ff.ub))


if __name__ == '__main__':
    main()
