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
    'Zn': 30, 'Br': 35, 'Rb': 37, 'I': 53, 'Cs': 55,
}
Z_ELEMENT = {z: s for s, z in ELEMENT_Z.items()}
ELEMENT_MASS = {  # only used to guess an element when none is given
    'H': 1.008, 'Li': 6.94, 'B': 10.81, 'C': 12.011, 'N': 14.007,
    'O': 15.999, 'F': 18.998, 'Na': 22.990, 'Mg': 24.305, 'Al': 26.9815384, 'Si': 28.086,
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
# d0 in kcal/mol/deg^2, phi0 in degrees (OpenMD's unsigned inversion dihedral)
HarmonicInversion = namedtuple('HarmonicInversion', 'd0 phi0')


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
    return sum(K * (1.0 + math.cos(math.radians(n * phi_deg - d)))
               for K, n, d in terms)


# ------------------------------------------------------------- model
class AtomType:
    __slots__ = ('name', 'element', 'mass', 'sigma', 'epsilon', 'desc',
                 'sigma14', 'epsilon14')

    def __init__(self, name, element, mass, sigma=None, epsilon=None, desc=''):
        self.name, self.element, self.mass = name, element, mass
        self.sigma, self.epsilon, self.desc = sigma, epsilon, desc
        self.sigma14 = self.epsilon14 = None   # optional 1-4 LJ (CHARMM style)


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
        if not isinstance(terms, HarmonicInversion):
            terms = merge_terms(terms)
        old = self.inversions.get(k)
        if old is not None and not _same_terms(old[0], terms):
            self.warn(f'inversion {k}: conflicting parameters '
                      f'{old[0]} vs {terms} (first kept)')
            return
        self.inversions[k] = (terms, note)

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
    for at in ff.atomtypes.values():
        elements.setdefault(at.element, Counter())[round(at.mass, 5)] += 1
    w('begin BaseAtomTypes')
    w('//name\tmass (amu)')
    for el in sorted(elements, key=lambda e: ELEMENT_Z.get(e, 99)):
        mass = elements[el].most_common(1)[0][0]
        if len(elements[el]) > 1:
            ff.warn(f'element {el}: multiple masses {dict(elements[el])}; '
                    f'using {mass}')
        w('%s\t%s' % (el, fmt(mass, 5)))
    w('end BaseAtomTypes')
    w('')

    names = sorted(ff.atomtypes, key=lambda n: (
        ELEMENT_Z.get(ff.atomtypes[n].element, 99), natural_key(n)))

    w('begin AtomTypes')
    w('//name\tbaseatomtype')
    for n in names:
        at = ff.atomtypes[n]
        w('%s\t%s%s' % (n, at.element, ('\t\t# ' + at.desc) if at.desc else ''))
    w('end AtomTypes')
    w('')

    w('begin ChargeAtomTypes')
    w('//name\tcharge' + ('   ' + charge_note if charge_note else ''))
    for n in names:
        q, note = ff.charges.get(n, (0.0, ''))
        w('%s\t%s%s' % (n, fmt(q, 4), ('\t# ' + note) if note else ''))
    w('end ChargeAtomTypes')
    w('')

    w('begin LennardJonesAtomTypes')
    w('//name\tepsilon(kcal/mol)\tsigma(Angstroms)\t[epsilon14\tsigma14: 1-4 pairs only]')
    dropped = []
    for n in names:
        at = ff.atomtypes[n]
        if at.epsilon is None:
            continue
        if (drop_zero_lj and is_zero_lj(at.epsilon, at.sigma)
                and at.epsilon14 is None):
            dropped.append(n)
            continue
        extra = ''
        if at.epsilon14 is not None:
            extra = '\t%s\t%s' % (fmt(at.epsilon14, 6), fmt(at.sigma14, 6))
        w('%s\t%s\t%s%s' % (n, fmt(at.epsilon, 6), fmt(at.sigma, 6), extra))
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
    for k in sorted(ff.torsions, key=lambda k: [natural_key(t) for t in k]):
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
    w('//Center\tSat1\tSat2\tSat3\tImproperCosine Kchi n delta')
    w('//  or  Harmonic d0 phi0   (V = 1/2 d0 (phi - phi0)^2; d0 in '
      'kcal/mol/deg^2, phi0 in deg)')
    for k in sorted(ff.inversions, key=lambda k: [natural_key(t) for t in k]):
        terms, note = ff.inversions[k]
        if isinstance(terms, HarmonicInversion):
            w('\t'.join(k) + '\tHarmonic\t%.6g\t%s' % (
                terms.d0, fmt(terms.phi0, 3)) + (('\t# ' + note) if note else ''))
            continue
        if len(terms) != 1:
            ff.warn(f'inversion {k}: {len(terms)} terms; ImproperCosine in '
                    f'OpenMD only honors a single term')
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


# TIP4P (opls_113/114/115 in ffnonbonded.itp, charges from tip4p.itp).
# Rigid in OpenMD, so only nonbonded types are needed.  Names follow
# Madrid2019.frc; the massless M site is an EP.
TIP4P = (  # name, base element, mass, charge, epsilon (kcal/mol), sigma (A), desc
    ('O_TIP4P', 'O', 15.9994, 0.0, 0.64852 / KJ_PER_KCAL, 3.15365,
     'O TIP4P water (opls_113)'),
    ('H_TIP4P', 'H', 1.008, 0.52, 0.0, 0.0, 'H TIP4P water (opls_114)'),
    ('EP_TIP4P', 'EP', 0.0, -1.04, 0.0, 0.0,
     'M (massless virtual site) TIP4P water (opls_115)'),
)


def add_tip4p(ff):
    for n, el, m, q, eps, sig, desc in TIP4P:
        ff.atomtypes[n] = AtomType(n, el, m, sig, eps, desc)
        ff.charges[n] = (q, '')
