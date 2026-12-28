#!/usr/bin/env python3
"""omdff.py -- shared model, unit conversions and OpenMD .frc writer used by
charmm2frc.py and gromacs2frc.py.

Conventions used throughout (all internal values are in OpenMD's frc units):

  distances   Angstrom
  energies    kcal/mol
  angles      degrees (force constants per radian^2)

  bond   V = K (r - r0)^2             stored as K  (CHARMM/Amber convention)
  bend   V = K (theta - theta0)^2     stored as K  (CHARMM/Amber convention)
         -> the frc Options block sets Bond/BendForceConstantScaling 2.0 so
            that OpenMD's own V = 1/2 k (x - x0)^2 reproduces these.
  torsion  V = sum_i K_i [1 + cos(n_i phi - delta_i)]
  inversion V = sum_i K_i [1 + cos(n_i psi - delta_i)]     (ImproperCosine)

OpenMD's `Opls` torsion is V = 1/2 [v1 (1+cos phi) + v2 (1-cos 2phi)
+ v3 (1+cos 3phi)], so a standard-phase CHARMM-style term list maps with
v_n = 2 K_n exactly (including the constant offset).
"""
import datetime
import math
import os
import re
import sys
from collections import Counter, OrderedDict, namedtuple
from math import comb

KJ_PER_KCAL = 4.184
RMIN_TO_SIGMA = 2.0 ** (-1.0 / 6.0)  # sigma = Rmin * 2^(-1/6)

ELEMENT_Z = {
    'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8,
    'F': 9, 'Ne': 10, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15,
    'S': 16, 'Cl': 17, 'Ar': 18, 'K': 19, 'Ca': 20, 'Fe': 26, 'Cu': 29,
    'Zn': 30, 'Br': 35, 'Kr': 36, 'Rb': 37, 'Sr': 38, 'I': 53, 'Xe': 54,
    'Cs': 55, 'Ba': 56, 'La': 57, 'Nd': 60, 'Eu': 63, 'Gd': 64, 'Yb': 70,
    'Ac': 89, 'Th': 90, 'U': 92, 'Am': 95,
}
Z_ELEMENT = {z: s for s, z in ELEMENT_Z.items()}
ELEMENT_MASS = {  # only used to guess an element when none is given
    'H': 1.008, 'Li': 6.94, 'B': 10.81, 'C': 12.011, 'N': 14.007,
    'O': 15.999, 'F': 18.998, 'Na': 22.990, 'Mg': 24.305, 'Al': 26.982, 'Si': 28.086,
    'P': 30.974, 'S': 32.06, 'Cl': 35.45, 'K': 39.098, 'Ca': 40.078,
    'Fe': 55.845, 'Cu': 63.546, 'Zn': 65.38, 'Br': 79.904, 'I': 126.904,
}

WILDCARD = 'X'


# ---------------------------------------------------------------- helpers
def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', s)]


def canonical_element(sym):
    """'NA' -> 'Na', 'cl' -> 'Cl'; returns None if not recognised."""
    s = sym.strip().capitalize()
    return s if s in ELEMENT_Z else None


def element_from_mass(mass):
    best = min(ELEMENT_MASS, key=lambda e: abs(ELEMENT_MASS[e] - mass))
    return best if abs(ELEMENT_MASS[best] - mass) < 0.6 else None


def angle_diff(a, b):
    """Smallest absolute difference between two angles in degrees."""
    return abs((a - b + 180.0) % 360.0 - 180.0)


def fmt(x, nd=6):
    """Fixed-point with trailing zeros trimmed (but always one decimal)."""
    if abs(x) < 0.5 * 10 ** (-nd):
        x = 0.0
    s = f'{x:.{nd}f}'.rstrip('0')
    return s + '0' if s.endswith('.') else s


# ------------------------------------------------------ canonical keys
def bond_key(a, b):
    return (a, b) if a <= b else (b, a)


def angle_key(a, b, c):
    return (a, b, c) if a <= c else (c, b, a)


def torsion_key(a, b, c, d):
    return min((a, b, c, d), (d, c, b, a))


def inversion_key(center, sats):
    """OpenMD matches an inversion on (center, unordered satellites)."""
    return (center,) + tuple(sorted(sats))


# ------------------------------------------------ torsion conversions
# Standard OPLS phases: n=1 -> 0, n=2 -> 180, n=3 -> 0, n=4 -> 180, n=5 -> 0
STD_PHASE = {1: 0.0, 2: 180.0, 3: 0.0, 4: 180.0, 5: 0.0}


def terms_to_opls(terms, tol=1e-3):
    """[(K, n, delta)] -> (v1, v2, v3), or None if not exactly representable
    in OpenMD's three-term `Opls` form (n>3, or non-standard phase)."""
    v = {1: 0.0, 2: 0.0, 3: 0.0}
    for K, n, d in terms:
        if n not in v or angle_diff(d, STD_PHASE[n]) > tol:
            return None
        v[n] += 2.0 * K
    return v[1], v[2], v[3]


# Harmonic inversion  V = 1/2 d0 (phi - phi0)^2  (OpenMD `Harmonic`);
# d0 in kcal/mol/deg^2, phi0 in degrees; planar is phi = 180
HarmonicInversion = namedtuple('HarmonicInversion', 'd0 phi0')

# CHARMM improper  V = K (psi - psi0)^2, psi = dihedral A-B-C-D with A central
# (OpenMD `CharmmImproper`); K in kcal/mol/rad^2, psi0 in degrees; planar is
# psi = 0.  sats = (B, C, D): unlike the other forms, the order matters.
CharmmImproper = namedtuple('CharmmImproper', 'K psi0 sats')


def merge_terms(terms):
    """Combine terms with identical (n, delta); sort by n."""
    acc = OrderedDict()
    for K, n, d in terms:
        key = (n, round(d % 360.0, 6))
        acc[key] = acc.get(key, 0.0) + K
    return sorted(((K, n, d) for (n, d), K in acc.items()),
                  key=lambda t: (t[1], t[2]))


def rb_to_terms(C, drop=1e-9):
    """Ryckaert-Bellemans coefficients C0..C5 (any energy unit; GROMACS
    convention V = sum C_k cos^k(psi), psi = phi - 180) -> Fourier terms.

    Returns (terms, const) where terms is [(K_n, n, std_phase_n)] with
    V = const + sum K_n [1 + cos(n phi - delta_n)] and `const` is the
    leftover constant offset (dropped when written to the frc; irrelevant
    to forces but reported)."""
    a = [0.0] * 6  # a[m] = coefficient of cos(m phi), a[0] = constant
    for k, c in enumerate(C):
        s = ((-1) ** k) * c  # cos(phi-180) = -cos(phi)
        for j in range(k + 1):
            a[abs(k - 2 * j)] += s * comb(k, j) / 2.0 ** k
    terms = []
    for n in range(1, 6):
        K = a[n] if STD_PHASE[n] == 0.0 else -a[n]
        if abs(K) > drop:
            terms.append((K, n, STD_PHASE[n]))
    const = a[0] - sum(K for K, _, _ in terms)
    return terms, const


def torsion_value(terms, phi_deg):
    if isinstance(terms, HarmonicInversion):
        return 0.5 * terms.d0 * angle_diff(phi_deg, terms.phi0) ** 2
    if isinstance(terms, CharmmImproper):       # phi_deg is psi
        return terms.K * math.radians(angle_diff(phi_deg, terms.psi0)) ** 2
    return sum(K * (1.0 + math.cos(math.radians(n * phi_deg - d)))
               for K, n, d in terms)


# ------------------------------------------------------------- model
class AtomType:
    __slots__ = ('name', 'element', 'mass', 'sigma', 'epsilon', 'desc',
                 'sigma14', 'epsilon14', 'base', 'group')

    def __init__(self, name, element, mass, sigma=None, epsilon=None, desc=''):
        self.name, self.element, self.mass = name, element, mass
        self.sigma, self.epsilon, self.desc = sigma, epsilon, desc
        self.sigma14 = self.epsilon14 = None   # optional 1-4 LJ (CHARMM style)
        self.base = None    # parent atom type if not the element (water models)
        self.group = None   # 'water' for types added from Water.frc


class ForceField:
    def __init__(self, name='OPLS-AA/M'):
        self.name = name
        self.atomtypes = OrderedDict()  # name -> AtomType
        self.bonds = {}       # key -> (r0, K, note)
        self.angles = {}      # key -> (theta0, K, note)
        self.ub = {}          # angle key -> (Kub, S0)  Urey-Bradley 1-3 term
        self.torsions = {}    # key -> list of (K, n, delta)
        self.inversions = {}  # key -> (list of (K,n,delta), note)
        self.charges = {}     # type name -> (charge, note)
        self.options = OrderedDict()
        self.header = []
        self.type_masses = False  # write a mass for types unlike their element
        self.warnings = []

    def warn(self, msg):
        self.warnings.append(msg)

    # -- add helpers: later definitions replace earlier ones (CHARMM
    #    semantics) but disagreements are reported.
    def add_bond(self, a, b, r0, K, note=''):
        k = bond_key(a, b)
        old = self.bonds.get(k)
        if old and (abs(old[0] - r0) > 1e-6 or abs(old[1] - K) > 1e-6):
            self.warn(f'bond {k} redefined: {old[:2]} -> {(r0, K)}')
        self.bonds[k] = (r0, K, note)

    def add_angle(self, a, b, c, th0, K, note=''):
        k = angle_key(a, b, c)
        old = self.angles.get(k)
        if old and (abs(old[0] - th0) > 1e-6 or abs(old[1] - K) > 1e-6):
            self.warn(f'angle {k} redefined: {old[:2]} -> {(th0, K)}')
        self.angles[k] = (th0, K, note)

    def set_torsion(self, a, b, c, d, terms):
        k = torsion_key(a, b, c, d)
        terms = merge_terms(terms)
        old = self.torsions.get(k)
        if old is not None and not _same_terms(old, terms):
            self.warn(f'torsion {k} redefined (later definition kept)')
        self.torsions[k] = terms

    def set_inversion(self, center, sats, terms, note=''):
        k = inversion_key(center, sats)
        if not isinstance(terms, (HarmonicInversion, CharmmImproper)):
            terms = merge_terms(terms)
        old = self.inversions.get(k)
        if old is not None and not _same_terms(old[0], terms):
            self.warn(f'inversion {k}: conflicting parameters '
                      f'{old[0]} vs {terms} (first kept)')
            return
        self.inversions[k] = (terms, note)

    def rename_base_collisions(self, extra=('O', 'H', 'D', 'EP', 'LP')):
        """OpenMD keeps BaseAtomTypes and AtomTypes in one namespace and
        ignores an atom type named like a base type (its LJ/charge lines then
        land on the base type).  Append '_' to any such atom type."""
        bases = {at.element for at in self.atomtypes.values()} | set(extra)
        ren = {n: n + '_' for n in self.atomtypes if n in bases}
        if not ren:
            return ren
        f = lambda x: ren.get(x, x)
        new = OrderedDict()
        for n, at in self.atomtypes.items():
            at.name = f(n)
            if at.base in ren:
                at.base = ren[at.base]
            new[at.name] = at
        self.atomtypes = new
        self.charges = {f(k): v for k, v in self.charges.items()}
        self.bonds = {bond_key(*map(f, k)): v for k, v in self.bonds.items()}
        self.angles = {angle_key(*map(f, k)): v for k, v in self.angles.items()}
        self.ub = {angle_key(*map(f, k)): v for k, v in self.ub.items()}
        self.torsions = {torsion_key(*map(f, k)): v
                         for k, v in self.torsions.items()}
        self.inversions = {
            inversion_key(f(k[0]), map(f, k[1:])):
            (t._replace(sats=tuple(map(f, t.sats)))
             if isinstance(t, CharmmImproper) else t, note)
            for k, (t, note) in self.inversions.items()}
        self.warn('atom types renamed to avoid base-type name clash: '
                  + ', '.join('%s->%s' % kv for kv in sorted(ren.items())))
        return ren

    # -- consistency
    def referenced_types(self):
        used = set()
        for k in self.bonds:
            used.update(k)
        for k in self.angles:
            used.update(k)
        for k in self.torsions:
            used.update(k)
        for k in self.inversions:
            used.update(k)
        used.discard(WILDCARD)
        return used

    def drop_orphans(self):
        """Remove bonded parameters that mention atom types which are not
        defined (e.g. parameters whose MASS lines are commented out)."""
        known = set(self.atomtypes)
        n = 0
        for table in (self.bonds, self.angles, self.torsions, self.inversions):
            for k in list(table):
                if any(t != WILDCARD and t not in known for t in k):
                    del table[k]
                    n += 1
        if n:
            self.warn(f'dropped {n} bonded parameter(s) referring to '
                      f'undefined atom types')
        return n


def _same_terms(t1, t2, tol=1e-6):
    if isinstance(t1, CharmmImproper) or isinstance(t2, CharmmImproper):
        # exchanging B and C only changes the sign of psi
        return (isinstance(t1, CharmmImproper)
                and isinstance(t2, CharmmImproper)
                and abs(t1.K - t2.K) < tol
                and t1.sats[2] == t2.sats[2]
                and (angle_diff(t1.psi0, t2.psi0) < 1e-3
                     and (t1.sats == t2.sats
                          or angle_diff(2 * t1.psi0, 0.0) < 1e-3)))
    if isinstance(t1, HarmonicInversion) or isinstance(t2, HarmonicInversion):
        return (isinstance(t1, HarmonicInversion)
                and isinstance(t2, HarmonicInversion)
                and abs(t1.d0 - t2.d0) <= 1e-6 * max(abs(t1.d0), 1e-12)
                and abs(t1.phi0 - t2.phi0) < 1e-6)
    if len(t1) != len(t2):
        return False
    return all(a[1] == b[1] and abs(a[0] - b[0]) < tol
               and angle_diff(a[2], b[2]) < 1e-3
               for a, b in zip(sorted(t1, key=lambda t: t[1]),
                               sorted(t2, key=lambda t: t[1])))


# ------------------------------------------------------------ writer
ZERO_SIGMA = 0.01   # A: sigma below this with epsilon == 0 counts as 'no LJ'


def is_zero_lj(eps, sigma):
    return eps is not None and eps == 0.0 and sigma is not None and sigma < ZERO_SIGMA


def add_drop_arg(ap):
    ap.add_argument('--drop-zero-lj', action='store_true',
                    help='omit atom types with epsilon = 0 and sigma ~ 0 from '
                         'LennardJonesAtomTypes (no LJ interaction either way; '
                         'but the hydrodynamics ShapeBuilder then uses element '
                         'vdW radii, and EP types would be fatal there)')


def write_frc(ff, path, banner=None, charge_note=None, drop_zero_lj=False):
    ff.rename_base_collisions()
    L = []
    w = L.append
    w('// OpenMD force field file: %s' % ff.name)
    w('// Generated %s by %s' % (datetime.date.today().isoformat(),
                                 banner or 'omdff.py'))
    for h in ff.header:
        w('// ' + h if h else '//')
    w('')
    w('begin Options')
    for k, v in ff.options.items():
        w('\t%-28s%s' % (k, v))
    w('end Options')
    w('')

    # ---- base atom types (one per element, ordered by Z)
    elements = {}
    base_mass = {}
    for at in ff.atomtypes.values():
        if at.group == 'class':
            continue
        elements.setdefault(at.element, Counter())[round(at.mass, 5)] += 1
    w('begin BaseAtomTypes')
    w('//name\tmass (amu)')
    for el in sorted(elements, key=lambda e: ELEMENT_Z.get(e, 99)):
        mass = elements[el].most_common(1)[0][0]
        base_mass[el] = mass
        if len(elements[el]) > 1 and not ff.type_masses:
            ff.warn(f'element {el}: multiple masses {dict(elements[el])}; '
                    f'using {mass}')
        w('%s\t%s' % (el, fmt(mass, 5)))
    w('end BaseAtomTypes')
    w('')

    # water types (Water.frc) follow the force field's own types; a parent
    # type is always written before its children
    names = sorted(ff.atomtypes, key=lambda n: (
        ff.atomtypes[n].group == 'water',
        ELEMENT_Z.get(ff.atomtypes[n].element, 99),
        ff.atomtypes[n].base is not None, natural_key(n)))

    def water_banner(seq):
        seen = [False]

        def hit(n):
            if ff.atomtypes[n].group == 'water' and not seen[0]:
                seen[0] = True
                w('// ---- water models (Water.frc) ----')
        return hit

    w('begin AtomTypes')
    w('//name\tbaseatomtype' + ('\t[mass, if not that of the element]'
                                if ff.type_masses else ''))
    hit = water_banner(names)
    for n in names:
        hit(n)
        at = ff.atomtypes[n]
        mass = ''
        if (ff.type_masses and at.group is None
                and abs(at.mass - base_mass[at.element]) > 1e-5):
            mass = '\t%s' % fmt(at.mass, 5)
        w('%s\t%s%s%s' % (n, at.base or at.element, mass,
                        ('\t\t# ' + at.desc) if at.desc else ''))
    w('end AtomTypes')
    w('')

    w('begin ChargeAtomTypes')
    w('//name\tcharge' + ('   ' + charge_note if charge_note else ''))
    hit = water_banner(names)
    for n in names:
        if ff.atomtypes[n].group is not None and n not in ff.charges:
            continue            # neutral water site: no line (as in Water.frc)
        hit(n)
        q, note = ff.charges.get(n, (0.0, ''))
        nd = 12 if ff.atomtypes[n].group == 'water' else 4  # keep Water.frc digits
        w('%s\t%s%s' % (n, fmt(q, nd), ('\t# ' + note) if note else ''))
    w('end ChargeAtomTypes')
    w('')

    w('begin LennardJonesAtomTypes')
    w('//name\tepsilon(kcal/mol)\tsigma(Angstroms)\t[epsilon14\tsigma14: 1-4 pairs only]')
    dropped = []
    hit = water_banner(names)
    for n in names:
        at = ff.atomtypes[n]
        if at.epsilon is None:
            continue
        if at.group == 'water':
            hit(n)
        # OpenMD stops on an LJ type with sigma = 0 (OPLS H on O, N, S), so
        # those are always left out; --drop-zero-lj also drops tiny sigmas
        if (is_zero_lj(at.epsilon, at.sigma) and at.epsilon14 is None
                and (drop_zero_lj or at.sigma < 1e-6)):
            dropped.append(n)
            continue
        extra = ''
        if at.epsilon14 is not None:
            extra = '\t%s\t%s' % (fmt(at.epsilon14, 6), fmt(at.sigma14, 6))
        nd = 10 if at.group == 'water' else 6
        w('%s\t%s\t%s%s' % (n, fmt(at.epsilon, nd), fmt(at.sigma, nd), extra))
    if dropped:
        w('// Omitted (epsilon = 0, sigma ~ 0; no LJ interaction): ' + ' '.join(dropped))
        eps_t = [n for n in dropped if n.startswith('EP') or ff.atomtypes[n].element == 'EP']
        if eps_t:
            ff.warn('--drop-zero-lj removed extra-point type(s) %s; the '
                    'hydrodynamics ShapeBuilder cannot build a shape for them'
                    % ' '.join(eps_t))
    w('end LennardJonesAtomTypes')
    w('')

    w('begin BondTypes')
    w('//Atom1\tAtom2\tHarmonic\tb0 (A)\tK (kcal/mol/A^2; V=K(r-b0)^2)')
    for k in sorted(ff.bonds, key=lambda k: [natural_key(t) for t in k]):
        r0, K, note = ff.bonds[k]
        w('%s\t%s\tHarmonic\t%s\t%s%s' % (k[0], k[1], fmt(r0, 5), fmt(K, 4),
                                           ('\t# ' + note) if note else ''))
    w('end BondTypes')
    w('')

    w('begin BendTypes')
    w('//Atom1\tAtom2\tAtom3\tHarmonic\ttheta0 (deg)\tK (kcal/mol/rad^2; '
      'V=K(theta-theta0)^2)')
    w('//  or  UreyBradley theta0 ktheta s0 kub  (ktheta and kub are written as '
      'K in V=K x^2;')
    w('//      Bend/BondForceConstantScaling is applied to them on reading)')
    for k in sorted(ff.angles, key=lambda k: [natural_key(t) for t in k]):
        th0, K, note = ff.angles[k]
        ub = ff.ub.get(k)
        if ub:  # ktheta, kub scaled by Bend/BondForceConstantScaling (2.0)
            w('%s\t%s\t%s\tUreyBradley\t%s\t%s\t%s\t%s%s' % (
                k + (fmt(th0, 4), fmt(K, 4), fmt(ub[1], 4),
                     fmt(ub[0], 4), ('\t# ' + note) if note else '')))
            continue
        w('%s\t%s\t%s\tHarmonic\t%s\t%s%s' % (k + (fmt(th0, 4), fmt(K, 4),
                                                    ('\t# ' + note) if note
                                                    else '')))
    w('end BendTypes')
    w('')

    w('begin TorsionTypes')
    w('//Atom1\tAtom2\tAtom3\tAtom4\tOpls v1 v2 v3 (kcal/mol) | '
      'Charmm Kchi n delta [...]')
    for k in sorted(ff.torsions, key=lambda k: (
            k.count(WILDCARD), [natural_key(t) for t in k])):
        terms = ff.torsions[k]
        opls = terms_to_opls(terms)
        if opls is not None:
            body = 'Opls\t' + '\t'.join(fmt(v, 5) for v in opls)
        else:
            body = 'Charmm\t' + '\t'.join(
                '%s\t%d\t%s' % (fmt(K, 5), n, fmt(d, 3)) for K, n, d in terms)
        w('\t'.join(k) + '\t' + body)
    w('end TorsionTypes')
    w('')

    w('begin InversionTypes')
    w('//Center\tSat1\tSat2\tSat3\tImproperCosine Kchi n delta  [...]')
    if any(isinstance(t, CharmmImproper) for t, _ in ff.inversions.values()):
        w('//  or  CharmmImproper K psi0   (V = K (psi - psi0)^2; K in '
          'kcal/mol/rad^2, psi0 in deg;')
        w('//      psi = dihedral Center-Sat1-Sat2-Sat3, so the order of the '
          'satellites matters)')
    w('//  or  Harmonic d0 phi0   (V = 1/2 d0 (phi - phi0)^2; d0 in '
      'kcal/mol/deg^2, phi0 in deg)')
    for k in sorted(ff.inversions, key=lambda k: (
            k.count(WILDCARD), [natural_key(t) for t in k])):
        terms, note = ff.inversions[k]
        if isinstance(terms, CharmmImproper):
            w('\t'.join((k[0],) + terms.sats) + '\tCharmmImproper\t%s\t%s' % (
                fmt(terms.K, 5), fmt(terms.psi0, 3))
              + (('\t# ' + note) if note else ''))
            continue
        if isinstance(terms, HarmonicInversion):
            w('\t'.join(k) + '\tHarmonic\t%.6g\t%s' % (
                terms.d0, fmt(terms.phi0, 3)) + (('\t# ' + note) if note else ''))
            continue
        body = 'ImproperCosine\t' + '\t'.join(
            '%s\t%d\t%s' % (fmt(K, 5), n, fmt(d, 3)) for K, n, d in terms)
        w('\t'.join(k) + '\t' + body + (('\t# ' + note) if note else ''))
    w('end InversionTypes')

    with open(path, 'w') as fh:
        fh.write('\n'.join(L) + '\n')


def default_options(ff, vdw14=0.5, elec14=0.5):
    """OPLS: geometric sigma and epsilon mixing; K(x-x0)^2 convention."""
    o = ff.options
    o['Name'] = '"%s"' % ff.name
    o['DistanceMixingRule'] = 'Geometric'
    o['EnergyMixingRule'] = 'Geometric'
    o['vdW-14-scale'] = fmt(vdw14, 6)
    o['electrostatic-14-scale'] = fmt(elec14, 6)
    o['BondForceConstantScaling'] = '2.0'
    o['BendForceConstantScaling'] = '2.0'


def report(ff, out=sys.stderr):
    out.write('  atom types : %d\n' % len(ff.atomtypes))
    out.write('  bonds      : %d\n' % len(ff.bonds))
    out.write('  angles     : %d\n' % len(ff.angles))
    nop = sum(1 for t in ff.torsions.values() if terms_to_opls(t) is not None)
    out.write('  torsions   : %d (%d Opls, %d Charmm)\n'
              % (len(ff.torsions), nop, len(ff.torsions) - nop))
    out.write('  inversions : %d\n' % len(ff.inversions))
    if ff.warnings:
        out.write('  %d warning(s):\n' % len(ff.warnings))
        for m in ff.warnings[:40]:
            out.write('    - %s\n' % m)
        if len(ff.warnings) > 40:
            out.write('    ... and %d more\n' % (len(ff.warnings) - 40))


# ------------------------------------------------ descriptions, water
def load_atp(path):
    """GROMACS atomtypes.atp -> {OPLS number (str): description}."""
    out = {}
    with open(path) as fh:
        for line in fh:
            body, _, desc = line.partition(';')
            t = body.split()
            m = re.match(r'opls_(\d+)$', t[0]) if t else None
            if m and desc.strip():
                out[str(int(m.group(1)))] = ' '.join(desc.split())
    return out


def type_number(name):
    """'C135' -> '135', 'oplsm_135' -> '135'; None if no trailing number."""
    m = re.search(r'(\d+)$', name)
    return str(int(m.group(1))) if m else None


def apply_descriptions(ff, atp):
    """Fill AtomType.desc from the .atp table (matching on the OPLS number);
    returns the list of types left without a description."""
    missing = []
    for n, at in ff.atomtypes.items():
        d = atp.get(type_number(n) or '')
        if d:
            at.desc = d
        elif not at.desc:
            missing.append(n)
    return missing


# ------------------------------------------------ water models (Water.frc)
# OpenMD loads a single force field file, so every generated file carries the
# point-charge water models of OpenMD's Water.frc (SSD and other
# non-point-charge models are skipped).  Water.frc is read at generation
# time: by default the copy next to these scripts or the one in the directory
# above (forceFields/ in the OpenMD source), or --water-frc PATH.
_HERE = os.path.dirname(os.path.abspath(__file__))
WATER_FRC = os.path.join(_HERE, 'Water.frc')
if not os.path.exists(WATER_FRC):
    WATER_FRC = os.path.join(os.path.dirname(_HERE), 'Water.frc')
WaterType = namedtuple('WaterType', 'name parent element mass charge '
                                    'epsilon sigma desc')


def add_water_args(ap):
    ap.add_argument('--no-water', action='store_true',
                    help='do not add the water models of Water.frc')
    ap.add_argument('--water-frc', default=None, metavar='PATH',
                    help='Water.frc to take the water models from '
                         '(default: the one next to the '
                         'scripts, or in the directory above them)')


def _water_desc(name):
    if name in ('OW', 'HW', 'DW'):
        return 'generic water %s' % name[0]
    if '_' in name:
        el, model = name.split('_', 1)
        return '%s %s water' % (el, model)
    if name.endswith(('-O', '-H')):
        return '%s of %s water (Amber naming)' % (name[-1], name[:-2])
    return ''


def load_water(path=None, skip_prefixes=('SSD', 'TAP')):
    """Parse the point-charge water types out of an OpenMD Water.frc.
    Returns a list of WaterType, parents before children."""
    path = path or WATER_FRC
    if not os.path.exists(path):
        raise SystemExit('Water.frc not found at %s: use --water-frc PATH '
                         'or --no-water' % path)
    sec, data = None, {}
    with open(path) as fh:
        for line in fh:
            t = line.split('//')[0].split('#')[0].split()
            if not t:
                continue
            if t[0] == 'begin':
                sec = t[1]
                data.setdefault(sec, [])
            elif t[0] == 'end':
                sec = None
            elif sec:
                data[sec].append(t)
    masses = {t[0]: float(t[1]) for t in data.get('BaseAtomTypes', [])}
    charges = {t[0]: float(t[1]) for t in data.get('ChargeAtomTypes', [])}
    lj = {t[0]: (float(t[1]), float(t[2]))
          for t in data.get('LennardJonesAtomTypes', [])}
    parent = {t[0]: t[1] for t in data.get('AtomTypes', [])}
    out = []
    for name, par in parent.items():
        if name.startswith(skip_prefixes):
            continue
        el = par
        while el in parent:
            el = parent[el]
        if el not in masses:
            raise SystemExit('Water.frc: %s has no base atom type' % name)
        eps, sig = lj.get(name, (None, None))
        out.append(WaterType(name, par, el, masses[el], charges.get(name),
                             eps, sig, _water_desc(name)))
    return out


def add_water(ff, path=None):
    """Add the Water.frc point-charge water models to a ForceField.  Types
    the force field already defines (e.g. Amber OW/HW) are kept as they are."""
    emass = {}
    for at in ff.atomtypes.values():
        if at.mass is not None:         # OPLS classes have none
            emass.setdefault(at.element, at.mass)
    n_new = 0
    for wt in load_water(path):
        if wt.name in ff.atomtypes:
            ff.warn('water type %s already defined by the force field; kept'
                    % wt.name)
            continue
        at = AtomType(wt.name, wt.element, emass.get(wt.element, wt.mass),
                      wt.sigma, wt.epsilon, wt.desc)
        at.base = wt.parent if wt.parent != wt.element else None
        at.group = 'water'
        ff.atomtypes[wt.name] = at
        if wt.charge is not None:       # neutral sites: no line, as in Water.frc
            ff.charges[wt.name] = (wt.charge, '')
        n_new += 1
    return n_new
