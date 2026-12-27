#!/usr/bin/env python3
"""spica2frc.py -- SPICA coarse-grained force field (.prm) -> OpenMD .frc

    spica2frc.py --prm spica_protein_v2.prm -o SPICA.frc

Input is the parameter file distributed at https://www.spica-ff.org/ (the
format read by the SPICA group's setup_lmp).  Rules:

  bond  A B K r0             -> A B Harmonic r0 K            V = K (r-r0)^2
  angle A B C K th0 harmonic -> A B C Harmonic th0 K         V = K (th-th0)^2
  angle A B C K th0          -> A B C SDK th0 K sigma eps n m
        the harmonic term plus the A-C Mie potential, truncated at its minimum
        and shifted to zero there; sigma, eps, n, m come from the A-C pair line
  angle ... th0 = -1         -> comment only: th0 is taken from the protein
        structure, so it has to be given bend by bend in the molecule
  three-bead rings (His, Trp, inositol) get zero-strength bends, because OpenMD
        looks up a bend for every three connected beads
  dihedral A B C D charmm K n d  -> A B C D Charmm K n d
        plus a zero X X X X term, because OpenMD builds a torsion for every
        chain of four bonded beads and stops if it finds no type
  pair  A B ljN_M eps sigma  -> A B Mie sigma eps N M        (order swaps)

GB* and AB* (any backbone bead) become the parent types GB and AB.  The
secondary-structure variants (GBML, GBBS, ...) are children of GBM, GBB, ...,
so a pair the .prm does not list for a variant falls back to its parent.  That
is the rule setup_lmp uses.

The .prm has no masses or charges.  They are tabulated in BEADS below, from the
SPICA group's spica-tools (https://github.com/SPICA-group/spica-tools).
"""
import argparse
import datetime
import math
import re
import sys

Q = 1.0 / math.sqrt(80.0)    # unit charge scaled for eps_r = 80

# name: (mass, charge in units of Q, source, description)
#   T = spica_top.json;  P = gen_top_ENM.py (protein topologies);
#   S = OpenMD's SDK.frc;  I = inferred here, please verify
BEADS = {
    # solvent and ions
    'W':    (54.0460, 0, 'T', '(H2O)3'),
    'SOD':  (77.0342, 1, 'T', 'Na+(H2O)3'),
    'CLA':  (71.4796, -1, 'T', 'Cl-(H2O)2'),
    # lipid and surfactant head groups
    'NC':   (87.1647, 1, 'T', '-CH2CH2-N(CH3)3+, choline'),
    'NH':   (45.0843, 1, 'T', '-CH2CH2-NH3+, PE (87.16 and extra atoms with PS in spica_top.json)'),
    'NC4':  (73.14, 1, 'S', '(CH3)3N+-CH2-'),
    'SO4':  (96.06, -1, 'S', '-OSO3-'),
    'PH':   (94.9716, -1, 'T', '-PO4-'),
    'PHE':  (94.9716, -1, 'T', '-PO4-, PE'),
    'PHS':  (94.9714, -1, 'T', '-PO4-, sphingomyelin'),
    'CO':   (44.0087, -1, 'T', '-COO-, PS'),
    'OAG':  (75.0863, 0, 'T', 'glycerol head group of PG'),
    'OI1':  (60.0528, 0, 'T', 'inositol, two CHOH'),
    'OI2':  (60.0528, 0, 'T', 'inositol, two CHOH'),
    'OI3':  (43.0454, 0, 'T', 'inositol, C2 linked to phosphate'),
    'GL':   (41.0725, 0, 'T', '-CH2CHCH2-, glycerol backbone'),
    'GLO1': (58.0804, 0, 'T', 'glycerol of BMP lipids (type GLO in spica_top.json)'),
    'GLO2': (58.0804, 0, 'T', 'glycerol of BMP lipids (type GLO in spica_top.json)'),
    'EST1': (58.0358, 0, 'T', '-CH2CO2-, sn-2 chain'),
    'EST2': (58.0358, 0, 'T', '-CH2CO2-, sn-1 chain'),
    'EST':  (58.0358, 0, 'I', 'PEG-lipid linker; mass copied from EST1'),
    'GL2':  (27.0452, 0, 'T', '-CH2CH-, sphingosine'),
    'PEP':  (43.0247, 0, 'T', '-C(O)NH-, sphingosine'),
    'OAD':  (30.0260, 0, 'T', '-CHOH-, sphingosine'),
    'CMO':  (40.0639, 0, 'T', '-CH=CHCH2-, sphingosine'),
    'OA':   (31.0340, 0, 'T', 'HOCH2-'),
    'EO':   (44.0534, 0, 'T', '-CH2OCH2-'),
    'EOT':  (45.06, 0, 'S', 'CH3OCH2-'),
    # hydrocarbon
    'CM':   (42.0804, 0, 'T', '-CH2CH2CH2-'),
    'CT':   (43.0877, 0, 'T', 'CH3CH2CH2-'),
    'CT2':  (29.0615, 0, 'T', 'CH3CH2-'),
    'CMD2': (26.0378, 0, 'T', '-CH=CH-'),
    'CMD':  (42.0804, 0, 'T', 'polyunsaturated chain'),
    'CM4':  (56.1080, 0, 'T', '-(CH2)4-'),
    # sterols and cycloalkanes
    'OAB':  (30.0260, 0, 'T', 'sterol CHOH'),
    'CM2R': (28.0540, 0, 'T', 'sterol ring CH2CH2'),
    'CMDB': (39.0570, 0, 'T', 'sterol ring, C=CH'),
    'CMB':  (40.0650, 0, 'T', 'sterol ring (cholesterol)'),
    'CMR':  (41.0730, 0, 'T', 'sterol ring (cholesterol); 42.081 in cycloalkanes'),
    'CMR5': (41.0730, 0, 'T', 'sterol five-membered ring'),
    'CTBA': (27.0460, 0, 'T', 'sterol C-CH3'),
    'CTBB': (27.0460, 0, 'T', 'sterol C-CH3'),
    'CTB':  (42.0810, 0, 'T', 'sterol tail, branched'),
    'CM2':  (28.0540, 0, 'T', '-CH2CH2-'),
    'C2T':  (43.0890, 0, 'T', '(CH3)2CH-'),
    # aromatic
    'BER':  (19.5275, 0, 'P', 'one quarter of a benzene'),
    'XYR':  (33.5575, 0, 'P', 'substituted ring carbon with CH2 or CH3'),
    'PHR':  (35.5275, 0, 'P', 'phenol C-OH'),
    # side chains
    'VAL':  (43.0883, 0, 'P', 'Val'),
    'LEU':  (57.1151, 0, 'P', 'Leu'),
    'ILE':  (57.1151, 0, 'P', 'Ile'),
    'PRO':  (42.0804, 0, 'P', 'Pro'),
    'MET':  (75.1543, 0, 'P', 'Met'),
    'CYS':  (46.0928, 0, 'P', 'Cys'),
    'SER':  (31.0287, 0, 'P', 'Ser'),
    'THR':  (45.0555, 0, 'P', 'Thr'),
    'ASN':  (58.0543, 0, 'P', 'Asn'),
    'GLN':  (72.0811, 0, 'P', 'Gln'),
    'ASP':  (58.0258, -1, 'P', 'Asp'),
    'GLU':  (72.0526, -1, 'P', 'Glu'),
    'LY1':  (42.0804, 0, 'P', 'Lys, inner'),
    'LY2':  (31.0572, 1, 'P', 'Lys, CH2NH3+'),
    'AR1':  (42.0804, 0, 'P', 'Arg, inner'),
    'AR2':  (59.0706, 1, 'P', 'Arg, guanidinium'),
    'HI1':  (26.0378, 0, 'P', 'His'),
    'HI2':  (27.0256, 0, 'P', 'His'),
    'HI3':  (28.0335, 0, 'P', 'His'),
    'TR1':  (39.0567, 0, 'P', 'Trp'),
    'TR2':  (38.0488, 0, 'P', 'Trp'),
    'TR3':  (53.0634, 0, 'P', 'Trp'),
}
BB_MASS = {'GB': 56.0385, 'AB': 71.0732}
BB_WHERE = {'B': 'bead with no side chain bead', 'M': 'bead with a side chain bead',
            'T': 'chain end'}
BB_SS = {'': 'helix', 'L': 'loop', 'S': 'sheet'}
# three-bead rings: every pair is bonded, SPICA has no angle terms for them
RINGS = (('HI1', 'HI2', 'HI3'), ('TR1', 'TR2', 'TR3'), ('OI1', 'OI2', 'OI3'))
BB_RE = re.compile(r'^(GB|AB)([BMT])([LS]?)$')


def key(*t):
    t = tuple(t)
    return min(t, t[::-1])


def base(t):
    """GB* -> GB"""
    return t[:-1] if t.endswith('*') else t


def num(s):
    return '%.10g' % float(s)


def read_prm(path):
    P = {'bond': {}, 'angle': {}, 'dihedral': {}, 'pair': {}}
    nk = {'bond': 2, 'angle': 3, 'dihedral': 4, 'pair': 2}
    for n, line in enumerate(open(path), 1):
        body, _, ref = line.partition('#')
        w = body.split()
        if not w:
            continue
        if w[0] not in P:
            sys.exit('%s:%d: unknown record "%s"' % (path, n, w[0]))
        t, v = tuple(w[1:1 + nk[w[0]]]), w[1 + nk[w[0]]:]
        k = key(*t)
        if k in P[w[0]]:
            sys.stderr.write('  line %d repeats %s %s; last one kept\n'
                             % (n, w[0], '-'.join(t)))
        P[w[0]][k] = (t, v, ref.strip())
    return P


def mie(P, a, c):
    """(sigma, eps, n, m) as strings"""
    rec = P['pair'].get(key(a, c))
    if rec is None:
        return None
    style, eps, sig = rec[1][:3]
    m = re.match(r'^lj(\d+)_(\d+)$', style)
    if not m:
        sys.exit('pair %s %s: unknown style %s' % (a, c, style))
    return num(sig), num(eps), m.group(1), m.group(2)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--prm', required=True)
    ap.add_argument('-o', '--output', required=True)
    ap.add_argument('--name', default='SPICA')
    a = ap.parse_args()
    P = read_prm(a.prm)

    used = {base(t) for s in P.values() for k in s for t in k}
    bb = sorted(t for t in used if BB_RE.match(t))
    unknown = sorted(t for t in used
                     if t not in BEADS and t not in BB_MASS and t not in bb)
    P = {s: {k: r for k, r in d.items() if not set(map(base, k)) & set(unknown)}
         for s, d in P.items()}

    L = []
    out = L.append
    note = lambda ref: '\t# ' + ref if ref else ''
    out('// OpenMD force field file: %s' % a.name)
    out('// Generated %s by spica2frc.py from %s'
        % (datetime.date.today().isoformat(), 'spica_protein_v2.prm (SPICA v2.0, 2023.9.11)'
           if 'spica_protein_v2' in a.prm else a.prm.split('/')[-1]))
    out('''// SPICA coarse-grained force field, the successor to SDK: https://www.spica-ff.org/
//
// References (tags as used in the comments below):
//   sdk1    Shinoda, DeVane, Klein, Mol. Simul. 33, 27 (2007)
//   sdk2    Shinoda, DeVane, Klein, J. Phys. Chem. B 114, 6836 (2010)
//   sdk3    Shinoda, DeVane, Klein, Soft Matter 7, 6178 (2011)
//   rd      DeVane, Shinoda, Moore, Klein, J. Chem. Theory Comput. 5, 2115 (2009)
//   mkd     MacDermaid et al., J. Chem. Phys. 143, 243144 (2015)
//   ss      Seo, Shinoda, J. Chem. Theory Comput. 15, 762 (2019)
//   pro     Kawamoto et al., J. Chem. Theory Comput. 18, 3204 (2022)
//   pro.v2  Yamada et al., improved protein model (2023)
//   peg     PEGylated lipids; the SPICA authors mark EO and EOT with protein beads as unchecked
//
// Running SPICA:
//   * Charges are scaled by 1/sqrt(80) (+-0.1118), which stands in for a
//     relative permittivity of 80.  Do not apply a dielectric constant as well.
//   * The published model uses a 15 A cutoff with the Mie potential truncated,
//     not shifted, and full Ewald (PME or P3M) electrostatics.  In OpenMD that is
//     cutoffMethod = "EWALD_FULL"; cutoffRadius = 15.0;  the default,
//     SHIFTED_FORCE, also shifts the Mie potential.
//   * There are no mixing rules.  A pair not listed under NonBondedInteractions
//     (nor for its parent types) has NO van der Waals interaction, and OpenMD
//     does not warn about it.
//
// Proteins:
//   * GB* and AB* (Ala) are backbone beads: B = no side chain bead, M = side
//     chain bead attached, T = chain end.  No suffix = helix, L = loop, S = sheet.
//   * Chain ends carry +0.1118 (N) or -0.1118 (C); set these with charge
//     overrides in the molecule.
//   * Backbone bend angles come from the structure (130 degrees, K = 10, between
//     three loop beads), and SPICA proteins also need an elastic network or Go
//     terms.  All of these must be given in the molecule.  gen_top_ENM.py and
//     gen_top_Go.py in spica-tools work them out; they also override some of the
//     Phe and Tyr ring bends listed here.
//
// Mass sources: T, P = spica-tools; S = SDK.frc; I = inferred, please verify''')
    if unknown:
        out('// Omitted, because no mass or description was found: %s' % ' '.join(unknown))
    out('')
    out('begin Options')
    for k, v in (('Name', '"%s"' % a.name), ('BondForceConstantScaling', '2.0'),
                 ('BendForceConstantScaling', '2.0'), ('vdW-12-scale', '0.0'),
                 ('vdW-13-scale', '0.0'), ('vdW-14-scale', '1.0'),
                 ('electrostatic-12-scale', '0.0'), ('electrostatic-13-scale', '0.0'),
                 ('electrostatic-14-scale', '1.0')):
        out('\t%-27s %s' % (k, v))
    out('end Options\n')

    beads = [t for t in BEADS if t in used]
    out('begin BaseAtomTypes\n//name\tmass (amu)')
    for t in beads:
        m, q, src, d = BEADS[t]
        out('%s\t%.4f\t# [%s] %s' % (t, m, src, d))
    out('GB\t%.4f\t# [P] any backbone bead (GB* in SPICA); not used directly' % BB_MASS['GB'])
    out('AB\t%.4f\t# [P] any Ala backbone bead (AB* in SPICA); not used directly' % BB_MASS['AB'])
    out('end BaseAtomTypes\n')

    out('begin AtomTypes\n//name\tparent')
    for t in sorted(bb, key=lambda t: (t[:2] != 'GB', len(t), t)):
        g, w, s = BB_RE.match(t).groups()
        out('%s\t%s\t# %sbackbone %s, %s' % (t, g + w if s else g,
            'Ala ' if g == 'AB' else '', BB_WHERE[w], BB_SS[s]))
    out('end AtomTypes\n')

    out('begin ChargeAtomTypes\n//name\tcharge (e)')
    for t in beads:
        if BEADS[t][1]:
            out('%s\t%+.10f' % (t, BEADS[t][1] * Q))
    out('end ChargeAtomTypes\n')

    out('begin BondTypes\n//A\tB\tHarmonic\tr0 (A)\tK (kcal/mol/A^2)')
    for t, v, ref in P['bond'].values():
        out('%s\t%s\tHarmonic\t%s\t%s%s' % (*map(base, t), num(v[1]), num(v[0]), note(ref)))
    out('end BondTypes\n')

    out('begin BendTypes')
    out('//A\tB\tC\tHarmonic\ttheta0\tK (kcal/mol/rad^2)')
    out('//A\tB\tC\tSDK\ttheta0\tK\tsigma\tepsilon\tnRep\tmAtt\t(last four: A-C pair)')
    nsdk = nharm = 0
    open_ = []
    for t, v, ref in P['angle'].values():
        b = tuple(map(base, t))
        if float(v[1]) < 0:
            open_.append((b, num(v[0]), ref))
        elif 'harmonic' in v[2:]:
            nharm += 1
            out('%s\t%s\t%s\tHarmonic\t%s\t%s%s' % (*b, num(v[1]), num(v[0]), note(ref)))
        else:
            p = mie(P, t[0], t[2])
            if p is None:
                sys.exit('angle %s has no %s-%s pair line' % ('-'.join(t), t[0], t[2]))
            nsdk += 1
            out('%s\t%s\t%s\tSDK\t%s\t%s\t%s\t%s\t%s\t%s%s'
                % (*b, num(v[1]), num(v[0]), *p, note(ref)))
    out('// Closed three-bead rings have no angle terms in SPICA (all pairs are bonded), but')
    out('// OpenMD looks up a bend for every three connected beads:')
    for r in RINGS:
        if not set(r) <= set(beads):
            continue
        for i in range(3):
            b = (r[i - 2], r[i], r[i - 1])
            if key(*b) not in P['angle']:
                out('%s\t%s\t%s\tHarmonic\t60.0\t0.0\t# ring' % b)
    out('//')
    out('// theta0 comes from the protein structure for these.  Set each bend in the molecule')
    out('// as Harmonic(theta0, 2K): overrides are not scaled by BendForceConstantScaling.')
    for b, K, ref in open_:
        out('// %s\t%s\t%s\tK = %s%s' % (*b, K, note(ref)))
    out('end BendTypes\n')

    out('begin TorsionTypes\n//A\tB\tC\tD\tCharmm\tK\tn\tdelta\tV = K [1 + cos(n phi - delta)]')
    for t, v, ref in P['dihedral'].values():
        if v[0] != 'charmm':
            sys.exit('dihedral %s: unknown style %s' % ('-'.join(t), v[0]))
        out('%s\t%s\t%s\t%s\tCharmm\t%s\t%d\t%s%s'
            % (*map(base, t), num(v[1]), round(float(v[2])), num(v[3]), note(ref)))
    out('X\tX\tX\tX\tCharmm\t0.0\t1\t0.0\t# no torsion potential for any other bead sequence')
    out('end TorsionTypes\n')

    out('begin NonBondedInteractions\n//A\tB\tMie\tsigma (A)\tepsilon (kcal/mol)\tnRep\tmAtt')
    for t, v, ref in P['pair'].values():
        out('%s\t%s\tMie\t%s\t%s\t%s\t%s%s' % (*t, *mie(P, *t), note(ref)))
    out('end NonBondedInteractions')
    open(a.output, 'w').write('\n'.join(L) + '\n')

    sys.stderr.write('%s: %d beads + %d backbone types, %d bonds, %d SDK + %d harmonic bends '
                     '(%d more need theta0 from a structure), %d torsions, %d pairs\n'
                     % (a.output, len(beads), len(bb), len(P['bond']), nsdk, nharm,
                        len(open_), len(P['dihedral']), len(P['pair'])))
    if unknown:
        sys.stderr.write('  omitted (no mass known): %s\n' % ' '.join(unknown))


if __name__ == '__main__':
    main()
