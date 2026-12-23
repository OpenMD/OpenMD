#!/usr/bin/env python3
"""Convert the GROMACS-format OPLS-AA/M parameters (oplsaam.ff) to an OpenMD
.frc file.

Reads the OPLS-AA/M additions only:
    ffnonbonded_new.itp   [ atomtypes ]
    ffbonded_new.itp      [ bondtypes ] [ angletypes ] [ dihedraltypes ]
and, with --layered, the OPLS-AA files they are stacked on:
    ffnonbonded.itp       opls_NNN types, each with a shared bond_type (CT)
    ffbonded.itp          bonded terms keyed on the bond_type
The layered file writes each bond_type as an intermediate AtomType:
    opls_135 -> CT -> C        (OPLS-AA:   charge + LJ on opls_135)
    C135     -> CT -> C        (OPLS-AA/M: LJ and its own bonded terms)
so an OPLS-AA/M type uses its own terms where they exist and those of its
OPLS-AA class otherwise.  --strict removes that fallback (C135 -> C).

Atom types are named by the `bond_type` column (C135, H140, ...), the same
names the CHARMM files use.  Units: nm -> A, kJ/mol -> kcal/mol.

  bonds      V = 1/2 kb (r-b0)^2   stored as K = kb/2 (Options scale by 2.0)
  angles     V = 1/2 cth (t-t0)^2  stored as K = cth/2
  dihedrals  func 3 (RB)           -> Fourier terms -> Opls, or Charmm when
                                      not representable (n>3)
             func 1/9              -> K[1+cos(n phi - phi_s)]
  impropers  func 4 (central atom 3rd) -> ImproperCosine K n delta

Charges in the .itp atomtypes are all 0 (OPLS charges are residue-based), so
ChargeAtomTypes are written as 0.0; see charmm2frc.py for the CHARMM route.
"""
import argparse
import os
import re
import sys

import omdff as O

KJ = O.KJ_PER_KCAL


def records(path):
    """Yield (section, fields, comment) for each data line, with no
    preprocessor symbols defined (so #ifdef HEAVY_H blocks are skipped and
    their #else branches used); #define / #include lines are skipped."""
    section = None
    skip = False
    with open(path) as fh:
        for raw in fh:
            line, _, comment = raw.partition(';')
            line = line.strip()
            if line.startswith('#'):
                if line.startswith('#ifdef'):
                    skip = True
                elif line.startswith('#ifndef') or line.startswith('#endif'):
                    skip = False
                elif line.startswith('#else'):
                    skip = not skip
                continue
            if not line or skip:
                continue
            if line.startswith('['):
                section = line.strip('[] \t').lower()
                continue
            yield section, line.split(), comment.strip()


def parse_nonbonded(path, ff, nums):
    n = 0
    for sec, t, _ in records(path):
        if sec != 'atomtypes' or len(t) < 7:
            continue
        # name bond_type at.num mass charge ptype sigma epsilon
        bt, z, mass = t[1], int(t[2]), float(t[3])
        sigma, eps = float(t[-2]) * 10.0, float(t[-1]) / KJ
        el = O.element_by_z(z) if hasattr(O, 'element_by_z') else \
            next((e for e, zz in O.ELEMENT_Z.items() if zz == z), None)
        if el is None:
            el = O.element_from_mass(mass)
        if el is None:
            ff.warn(f'{bt}: cannot determine element')
            continue
        if bt in ff.atomtypes:
            old = ff.atomtypes[bt]
            if abs(old.sigma - sigma) > 1e-6 or abs(old.epsilon - eps) > 1e-6:
                ff.warn(f'{bt}: LJ redefined ({t[0]})')
            nums[bt].append(O.type_number(t[0]))
            continue
        ff.atomtypes[bt] = O.AtomType(bt, el, mass, sigma, eps)
        nums.setdefault(bt, []).append(O.type_number(t[0]))
        n += 1
    return n


# ------------------------------------------------------------ layered file
# Types of ffnonbonded.itp that are not written: water sites (Water.frc
# supplies the water models) and massless construction sites.
DROP_CLASSES = {'OW', 'HW', 'MW', 'OL', 'LP', 'MNH3', 'MNH2', 'MCH3A',
                'MCH3B'}
U_MASS = 238.02891      # opls_436 (U in UO2+) has mass 0 in the file

# ffbonded.itp gives the OPLS-AA impropers as macros to be placed by hand; its
# comments say which central atoms each is for.  Here they are keyed on the
# class of the central atom, since OpenMD generates one inversion for every
# atom with three bonds.  (macro, K in kJ/mol, centers, satellites)
MACRO_IMPROPERS = [
    ('improper_O_C_X_Y', 43.932, ('C', 'C_2', 'C_3'), 'XXX'),
    ('improper_X_NO_ON_NO', 43.932, ('NO',), 'XXX'),
    ('improper_N2_X_N2_N2', 43.932, ('CA',), ('N2', 'N2', 'N2')),
    ('improper_Z_N_X_Y', 4.184, ('N', 'N2', 'NA', 'N*'), 'XXX'),
    ('improper_Z_CM_X_Y', 62.76, ('CM', 'C='), 'XXX'),
    ('improper_Z_CA_X_Y', 4.6024, ('CA', 'CB', 'CN', 'CV', 'CW', 'CR', 'CK',
                                   'CQ', 'CS', 'C*', 'CX', 'CU', 'C!'), 'XXX'),
]


def parse_layered_types(legacy, new, ff, strict, atp):
    """opls_NNN and OPLS-AA/M types with their bond_type as parent."""
    dropped = []
    classes = {}
    types = []
    for sec, t, _ in records(legacy):
        if sec != 'atomtypes' or len(t) < 8:
            continue
        name, cls, z, mass, q = t[0], t[1], int(t[2]), float(t[3]), float(t[4])
        if cls in DROP_CLASSES:
            dropped.append(name)
            continue
        if cls == 'U':
            z, mass = 92, U_MASS
        types.append((name, cls, z, mass, q, float(t[-2]) * 10.0,
                      float(t[-1]) / KJ))
        classes.setdefault(cls, []).append(z)
    for cls, zs in classes.items():
        z = max(set(zs), key=zs.count)          # opls_009 (C2) is listed as Z=7
        at = O.AtomType(cls, O.Z_ELEMENT[z], None)
        at.group = 'class'
        n = len(zs)
        at.desc = 'OPLS-AA class (%d type%s)' % (n, '' if n == 1 else 's')
        ff.atomtypes[cls] = at
    legacy_class = {}
    for name, cls, z, mass, q, sig, eps in types:
        at = O.AtomType(name, ff.atomtypes[cls].element, mass, sig, eps)
        at.base = cls if name != cls else None  # SI, Cu2+, Fe2+: both in one
        m = re.match(r'opls_(\d+)', name)
        at.desc = (atp.get(str(int(m.group(1)))) or '') if m else ''
        ff.atomtypes[name] = at
        ff.charges[name] = (q, '')
        legacy_class[name] = cls
    n_new = 0
    for sec, t, _ in records(new):
        if sec != 'atomtypes' or len(t) < 7:
            continue
        num = O.type_number(t[0])
        cls = legacy_class['opls_%03d' % int(num)]
        el = ff.atomtypes[cls].element
        # oplsm_298 etc. reuse an OPLS-AA class name: name them like the rest
        shared = t[1] in classes
        name = '%s%s' % (el, num) if shared else t[1]
        # one mass per element in this layer (N900/N901 are listed as 14.0067)
        at = O.AtomType(name, el, float(t[3]), float(t[-2]) * 10.0,
                        float(t[-1]) / KJ)
        at.base = cls if (shared or not strict) else None
        at.desc = ('OPLS-AA/M ' + (atp.get(num) or '')).strip()
        ff.atomtypes[name] = at
        ff.charges[name] = (0.0, 'residue-dependent')
        n_new += 1
    n_cls = sum(1 for at in ff.atomtypes.values() if at.group == 'class')
    return len(types), n_cls, n_new, dropped


# OPLS-AA/M RNA types (par_opls_aam_rna-v3.inp).  Those numbered like an
# OPLS-AA type have the same charge and LJ and take its class; the rest are
# RNA-specific, or (C931) reuse the number of an unrelated OPLS-AA type, and are
# assigned here.  N936-N938 have the charges of opls_354B/333B/319B (N*).
RNA_PARENTS = {
    'C931': ('CT', "RNA C1' in A, G"),
    'C932': ('CT', "RNA C1' in C"),
    'C933': ('CT', "RNA C1' in U"),
    'C6448': ('CT', "RNA C5' in di/triphosphates"),
    'N936': ('N*', 'RNA glycosidic N9 in A, G'),
    'N937': ('N*', 'RNA glycosidic N1 in C'),
    'N938': ('N*', 'RNA glycosidic N1 in U'),
    'O6441': ('O2', 'RNA nonbridging O in di/triphosphates'),
    'O6442': ('OS', 'RNA bridging O in di/triphosphates'),
    'O6452': ('OS', 'RNA bridging O in di/triphosphates'),
    'O6934': ('OS', "RNA O3', O5' in phosphodiesters"),
    'P6450': ('P', 'RNA P in di/triphosphates'),
}
CHARMM_SOLVENT = {'OT', 'HT', 'SOD', 'CLA', 'MG'}   # use Water.frc / opls_ ions


def add_charmm(ff, par, top, strict, atp):
    """Add what only the CHARMM-format OPLS-AA/M files have: the RNA types with
    their bonded terms, and the charges of the types.  Returns the RNA types."""
    import charmm2frc as C
    cf = O.ForceField('charmm')
    residues, charges = C.parse_top(top, cf)
    impropers, _, _ = C.parse_par(par, cf, cf.warn)
    C.build_inversions(cf, impropers, residues)
    cf.drop_orphans()

    rna = [n for n in cf.atomtypes
           if n not in ff.atomtypes and n not in CHARMM_SOLVENT]
    for n in rna:
        at = cf.atomtypes[n]
        ref = ff.atomtypes.get('opls_%s' % O.type_number(n))
        if n in RNA_PARENTS:
            cls, desc = RNA_PARENTS[n]
        else:
            if (ref is None or abs(ref.sigma - at.sigma) > 1e-3
                    or abs(ref.epsilon - at.epsilon) > 1e-4) \
                    and not (ref is not None and ref.epsilon == at.epsilon == 0):
                raise SystemExit('RNA type %s does not match opls_%s; add it to '
                                 'RNA_PARENTS' % (n, O.type_number(n)))
            cls, desc = ref.base, 'RNA ' + (atp.get(O.type_number(n)) or '')
        at.base = None if strict else cls
        at.desc = ('OPLS-AA/M ' + desc).strip()
        ff.atomtypes[n] = at
    new = set(rna)
    for name in ('bonds', 'angles', 'torsions'):
        src, dst = getattr(cf, name), getattr(ff, name)
        for k, v in src.items():
            if new.intersection(k) and not CHARMM_SOLVENT.intersection(k):
                dst[k] = v
    for k, v in cf.inversions.items():
        if new.intersection(k):
            ff.inversions[k] = v

    # charges: the commonest value over the residues (they are the same in all
    # but two types); types these files lack take the opls_NNN charge
    for n, at in ff.atomtypes.items():
        if not at.desc.startswith('OPLS-AA/M'):
            continue
        cnt = charges.get(n)
        if not cnt:
            ff.charges[n] = (ff.charges['opls_%s' % O.type_number(n)][0], '')
            continue
        val, note = CHARGE_CHOICE.get(n, (cnt.most_common(1)[0][0], ''))
        if len(cnt) > 1 and n not in CHARGE_CHOICE:
            ff.warn('type %s: charges %s; using %g' % (n, dict(cnt), val))
        ff.charges[n] = (val, note)
    return rna


CHARGE_CHOICE = {
    'C157': (0.145, "-0.085 for C5' of nucleotides"),
    'O6934': (-0.54, "-0.655 for O5' of di/triphosphates"),
}


def add_macro_impropers(ff):
    for macro, k, centers, sats in MACRO_IMPROPERS:
        for c in centers:
            ff.set_inversion(c, tuple(sats), [(k / KJ, 2, 180.0)], macro)


def parse_bonded(path, ff):
    skipped = 0
    seen_impr = []
    for sec, t, _ in records(path):
        try:
            if sec == 'bondtypes' and len(t) >= 5:
                if int(t[2]) != 1:
                    skipped += 1
                    continue
                ff.add_bond(t[0], t[1], float(t[3]) * 10.0,
                            float(t[4]) / KJ / 100.0 / 2.0)
            elif sec == 'angletypes' and len(t) >= 6:
                if int(t[3]) != 1:
                    skipped += 1
                    continue
                ff.add_angle(t[0], t[1], t[2], float(t[4]),
                             float(t[5]) / KJ / 2.0)
            elif (sec == 'dihedraltypes' and len(t) == 6
                  and t[2] in ('1', '9')):      # i j func phase K n: X-i-j-X
                ff.torsions_append(O.WILDCARD, t[0], t[1], O.WILDCARD,
                                   float(t[4]) / KJ, int(t[5]), float(t[3]))
            elif sec == 'dihedraltypes' and len(t) >= 6:
                func = int(t[4])
                a, b, c, d = t[:4]
                if func == 3 and len(t) >= 11:
                    C = [float(x) / KJ for x in t[5:11]]
                    terms, _const = O.rb_to_terms(C)
                    ff.set_torsion(a, b, c, d, terms)
                elif func == 4 and len(t) >= 8:
                    phis, k, n = float(t[5]), float(t[6]) / KJ, int(t[7])
                    if c == O.WILDCARD:
                        ff.warn(f'improper {t[:4]}: wildcard center skipped')
                        continue
                    ff.set_inversion(c, (a, b, d), [(k, n, phis)])
                    seen_impr.append((a, b, c, d))
                elif func in (1, 9) and len(t) >= 8:
                    ff.torsions_append(a, b, c, d, float(t[6]) / KJ,
                                       int(t[7]), float(t[5]))
                else:
                    skipped += 1
        except ValueError:
            skipped += 1
    if skipped:
        ff.warn(f'{skipped} bonded record(s) with unsupported function '
                f'types or format skipped')
    return len(seen_impr)


def _torsions_append(self, a, b, c, d, K, n, delta):
    """Multiple func-1/9 lines with the same key add up."""
    k = O.torsion_key(a, b, c, d)
    self.torsions[k] = O.merge_terms(self.torsions.get(k, []) + [(K, n, delta)])


O.ForceField.torsions_append = _torsions_append


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ff-dir', required=True,
                    help='directory holding oplsaam.ff (the unpacked GROMACS bundle)')
    ap.add_argument('--nonbonded', default='ffnonbonded_new.itp')
    ap.add_argument('--bonded', default='ffbonded_new.itp')
    ap.add_argument('-o', '--output', required=True)
    O.add_drop_arg(ap)
    ap.add_argument('--name', default='OPLS-AA/M')
    ap.add_argument('--fudge-lj', type=float, default=0.5)
    ap.add_argument('--fudge-qq', type=float, default=0.5)
    ap.add_argument('--keep-orphans', action='store_true')
    ap.add_argument('--atp', help='atomtypes.atp (default: <ff-dir>/atomtypes.atp)')
    ap.add_argument('--layered', action='store_true',
                    help='include the OPLS-AA types and class-based bonded '
                         'terms (ffnonbonded.itp, ffbonded.itp)')
    ap.add_argument('--charmm-par', nargs='+', default=[],
                    help='with --layered: CHARMM-format OPLS-AA/M parameter files '
                         '(protein and RNA), for the RNA types')
    ap.add_argument('--charmm-top', nargs='+', default=[],
                    help='with --charmm-par: the topology files; also the source '
                         'of the charges of the OPLS-AA/M types')
    ap.add_argument('--strict', action='store_true',
                    help='with --layered: OPLS-AA/M types do not fall back to '
                         'OPLS-AA class parameters')
    O.add_water_args(ap)
    a = ap.parse_args(argv)
    if a.layered:
        return layered(a)

    ff = O.ForceField(a.name)
    nb = os.path.join(a.ff_dir, a.nonbonded)
    bd = os.path.join(a.ff_dir, a.bonded)
    nums = {}
    parse_nonbonded(nb, ff, nums)
    parse_bonded(bd, ff)
    atp_path = a.atp or os.path.join(a.ff_dir, 'atomtypes.atp')
    if os.path.exists(atp_path):
        atp = O.load_atp(atp_path)
        for bt, at in ff.atomtypes.items():
            ds = []
            for num in nums.get(bt, []):
                if atp.get(num) and atp[num] not in ds:
                    ds.append(atp[num])
            at.desc = ' / '.join(ds)
        miss = [n for n, at in ff.atomtypes.items() if not at.desc]
        if miss:
            ff.warn('no description in atomtypes.atp for: ' + ' '.join(miss))
    else:
        ff.warn(f'{atp_path} not found; AtomTypes carry no descriptions')
    if not a.keep_orphans:
        ff.drop_orphans()
    for typ in ff.atomtypes:
        ff.charges[typ] = (0.0, 'residue-dependent')
    if not a.no_water:
        O.add_water(ff, a.water_frc)

    O.default_options(ff, vdw14=a.fudge_lj, elec14=a.fudge_qq)
    ff.header = [
        'OPLS-AA/M (Robertson, Tirado-Rives, Jorgensen, JCTC 11, 3499 (2015)),',
        'converted from the GROMACS files (L. S. Dodda, oplsaam.ff) by',
        'gromacs2frc.py.  Sources: %s, %s.' % (a.nonbonded, a.bonded),
        '',
        'OPLS requires geometric (sigma and epsilon) mixing and 1-4 scaling of',
        '0.5 for both van der Waals and electrostatics; these are set in Options.',
        'Bond/bend constants are stored in the K(x-x0)^2 convention (hence the',
        '2.0 scaling factors); torsions are Opls (v = 2K) or Charmm.',
        '',
        'ChargeAtomTypes are 0.0 for the OPLS-AA/M types: OPLS-AA charges depend on',
        'the residue and must be given per atom in the molecule definitions.',
        'Water-model types (O_TIP4P, H_TIP4P-Ice, ...) come from Water.frc and carry their own charges.',
    ]
    O.write_frc(ff, a.output, banner='gromacs2frc.py', drop_zero_lj=a.drop_zero_lj)
    sys.stderr.write('wrote %s\n' % a.output)
    O.report(ff)


def layered(a):
    ff = O.ForceField(a.name)
    ff.type_masses = True
    path = lambda f: os.path.join(a.ff_dir, f)
    atp = O.load_atp(a.atp or path('atomtypes.atp'))
    nt, nc, nn, dropped = parse_layered_types(
        path('ffnonbonded.itp'), path(a.nonbonded), ff, a.strict, atp)
    parse_bonded(path('ffbonded.itp'), ff)
    parse_bonded(path(a.bonded), ff)
    rna = []
    if a.charmm_par or a.charmm_top:
        if not (a.charmm_par and a.charmm_top):
            raise SystemExit('--charmm-par and --charmm-top go together')
        rna = add_charmm(ff, a.charmm_par, a.charmm_top, a.strict, atp)
    add_macro_impropers(ff)
    if not a.keep_orphans:
        ff.drop_orphans()
    if not a.no_water:
        O.add_water(ff, a.water_frc)
    O.default_options(ff, vdw14=a.fudge_lj, elec14=a.fudge_qq)
    par = 'C' if a.strict else 'CT -> C'
    h = [
        'OPLS-AA with OPLS-AA/M (protein%s) layered on top.' % (', RNA' if rna else ''),
        'Written by gromacs2frc.py --layered from',
        '  the GROMACS files (oplsaam.ff, L. S. Dodda): OPLS-AA, OPLS-AA/M protein',
    ]
    if rna:
        h += ['  the CHARMM-format OPLS-AA/M files (https://jorgensenresearch.com/opls-aa-m,',
              '  CC BY 4.0): OPLS-AA/M RNA, and the charges of the OPLS-AA/M types']
    h += [
        '',
        'References',
        '  OPLS-AA: Jorgensen, Maxwell, Tirado-Rives, JACS 118, 11225 (1996), and',
        '           the later papers cited in forcefield.itp',
        '  OPLS-AA/M: Robertson, Tirado-Rives, Jorgensen, JCTC 11, 3499 (2015)',
        '',
        'THREE LEVELS OF TYPES',
        '  opls_135 -> CT -> C   OPLS-AA (%d types): charge and LJ on the numbered' % nt,
        '                        type, bonded terms on its class (%d classes)' % nc,
        '  C135 -> %-13s OPLS-AA/M (%d protein%s types): own charge, LJ and' % (
            par, nn, ', %d RNA' % len(rna) if rna else ''),
        '                        bonded terms%s' % (
            ' only (--strict)' if a.strict
            else '; those of the OPLS-AA class where it has none'),
        'Classes named like an element are written with a trailing _ (C_, N_, O_, H_).',
        '',
        'USE IN MOLECULE FILES',
        '- Use the numbered types.  Classes (CT, HC, ...) have no LJ or charge.',
    ]
    if rna:
        h += [
            '- All numbered types carry a charge.  Override it per atom where a molecule',
            "  needs another value: C5' (C157, -0.085) of nucleotides, O5' (O6934, -0.655)",
            '  of di/triphosphates, neutral Lys (N287 -0.90, H290 0.36, C292 0.06).']
    else:
        h += ['- OPLS-AA/M types have charge 0.0 here (no --charmm-top): give charges per',
              '  atom.']
    h += [
        '- C298 C299 C906 C912 N900 N901 H909 H910 (zwitterion and neutral-amine',
        '  termini) have no OPLS-AA/M bonded terms and always use their class.',
        '- The torsion N-C-CT-NT (neutral N terminus) is in neither parameter set.',
    ]
    h += (['- Terms missing from OPLS-AA/M are reported by OpenMD as missing.']
          if a.strict else
          ['- A term missing from OPLS-AA/M silently takes its OPLS-AA value; generate',
           '  with --strict to find such cases.'])
    h += [
        '',
        'REQUIRES the type lookup that ranks wildcards by the central atoms first',
        '(ForceField.cpp, typelookup.patch).  Without it an OPLS-AA torsion for a',
        'class can win over an OPLS-AA/M X-b-c-X torsion.',
        '',
        'IMPROPERS.  OPLS-AA/M impropers are keyed on types.  The OPLS-AA ones are',
        'macros in ffbonded.itp; they are assigned here by the class of the central',
        'atom, following the comments in that file (CX, CU and C! were added to its',
        'list of ring carbons).  Amines (NT) have none.',
        '',
        'NOT INCLUDED',
        '- The dih_* macros of ffbonded.itp (special torsions for diols, sugars,',
        '  diacids, perfluoroalkanes, ...): they are not keyed on types, so give them',
        '  in the molecule file where they apply.',
        '- OPLS water, lone-pair and construction sites (%d types); water models come' % len(dropped),
        '  from Water.frc.' + ('  Nor the CHARMM water and ion types: use opls_ ions.'
                               if rna else ''),
        '- GB/SA parameters (gbsa.itp).',
        '',
        'opls_436 (U) has mass 0 in ffnonbonded.itp; %s is used.' % U_MASS,
        'Geometric mixing and 1-4 scaling of 0.5 are set in Options.  Bond and bend',
        'constants are K in V = K (x-x0)^2, hence the 2.0 scaling factors.',
    ]
    ff.header = h
    O.write_frc(ff, a.output, banner='gromacs2frc.py --layered',
                drop_zero_lj=a.drop_zero_lj)
    sys.stderr.write('wrote %s\n  OPLS-AA %d types in %d classes, OPLS-AA/M %d '
                     'types; not written: %s\n' % (a.output, nt, nc, nn,
                                                   ' '.join(dropped)))
    O.report(ff)


if __name__ == '__main__':
    main()
