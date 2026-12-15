#!/usr/bin/env python3
"""Convert the GROMACS-format OPLS-AA/M parameters (oplsaam.ff) to an OpenMD
.frc file.

Reads the OPLS-AA/M additions only:
    ffnonbonded_new.itp   [ atomtypes ]
    ffbonded_new.itp      [ bondtypes ] [ angletypes ] [ dihedraltypes ]
The legacy OPLS-AA/L files (ffnonbonded.itp / ffbonded.itp) are not
supported: their bonded terms are keyed on shared bond_type names (C2, CH...)
that do not identify a unique atom type.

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
import sys

import omdff as O

KJ = O.KJ_PER_KCAL


def records(path):
    """Yield (section, fields, comment) for each data line, honouring
    #ifdef/#else/#endif by taking the first branch's *else* (the default,
    non-HEAVY_H, non-define-dependent one is not needed here), and
    skipping #define / #include lines."""
    section = None
    with open(path) as fh:
        for raw in fh:
            line, _, comment = raw.partition(';')
            line = line.strip()
            if not line or line.startswith('#'):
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
    ap.add_argument('--no-water', action='store_true',
                    help='omit the TIP4P water types')
    a = ap.parse_args(argv)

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
        O.add_tip4p(ff)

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
        'O_TIP4P/H_TIP4P/EP_TIP4P (rigid TIP4P water, tip4p.itp) carry their charges.',
    ]
    O.write_frc(ff, a.output, banner='gromacs2frc.py', drop_zero_lj=a.drop_zero_lj)
    sys.stderr.write('wrote %s\n' % a.output)
    O.report(ff)


if __name__ == '__main__':
    main()
