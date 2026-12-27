# opls2omd: OPLS-AA/M to OpenMD
OPLS-AA/M is distributed by the [Jorgensen lab](https://jorgensenresearch.com/opls-aa-m) in both CHARMM and GROMACS formats.  

    charmm2frc.py   CHARMM par/top  -> .frc   (protein + RNA, water, ions)
    gromacs2frc.py  oplsaam.ff      -> .frc   (OPLS-AA/M ffbonded_new/ffnonbonded_new)
    ligpargen2inc.py, resi2inc.py   molecules (.inc) from LigParGen files / CGenFF residues
    spica2frc.py    SPICA .prm -> .frc
    omdff.py        shared model/writer;  test_omdff.py  unit tests
    compare_frc.py  A.frc B.frc     cross-check; also the type lookup used by ligpargen2inc.py

    python3 charmm2frc.py --par par_opls_aam.inp par_opls_aam_rna-v3.inp \
        --top top_opls_aam.inp top_opls_aam_na.inp -o OPLS-AAM.frc
    python3 gromacs2frc.py --ff-dir oplsaam.ff -o OPLS-AAM_gromacs.frc

Conventions
- Options: geometric sigma/epsilon mixing, vdW-14-scale and electrostatic-14-scale 0.5,
  Bond/BendForceConstantScaling 2.0 (OPLS stores K(x-x0)^2; OpenMD's Harmonic bond is k/2 x^2).
- BaseAtomTypes are elements; AtomTypes are the OPLS-AA/M class names (C135, H140, ...).
- LennardJonesAtomTypes: epsilon then sigma. CHARMM sigma = Rmin * 2^(-1/6).
- Torsions: `Opls v1 v2 v3` (v = 2K) when exactly representable, otherwise `Charmm K n delta ...`
  (the RNA set has n = 4 terms).  GROMACS RB coefficients are converted analytically.
- Impropers: InversionTypes `ImproperCosine K 2 180`, center first, satellites unordered.
  A CHARMM improper (i, j=center, k, l) maps to satellites (i, l, k) in molecule definitions.
- Charges depend on the residue: types with one charge carry it; the rest are 0.0 and must be
  overridden per atom in molecule definitions (as gaff2.frc does).
- Per the Jorgensen files, nucleoside/nucleotide parameters lack phosphodiester terms and are
  not suitable for DNA/RNA chains.

Atom type descriptions and water
- AtomTypes lines carry `# description` comments from GROMACS `atomtypes.atp`, matched on the OPLS
  number (C135 -> opls_135).  gromacs2frc.py reads `<ff-dir>/atomtypes.atp`; charmm2frc.py takes
  `--atp atomtypes.atp` and falls back to the CHARMM MASS-line comments.  Where several GROMACS
  types share one bond_type name (CT, CT_2, NT) the descriptions are joined with " / ".
  The 11 CHARMM nucleic-acid types (C932, C6448, P6450, ...) have no description upstream.
- Rigid TIP4P water (O_TIP4P, H_TIP4P, EP_TIP4P; opls_113-115, tip4p.itp) is added to both
  outputs: charges 0.0/0.52/-1.04, O LJ eps 0.155 kcal/mol, sigma 3.15365 A, no bonded terms.
  Geometry for a molecule definition: r(OH) 0.9572 A, HOH 104.52 deg, EP 0.15 A from O on the
  bisector.  `--no-water` omits them.  CHARMM's own OT/HT water types are still present in the
  CHARMM-derived file.

## CGenFF
CGenFF parameters are [distributed by the MacKerrell lab.](https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/toppar_all36a_cgenff.tgz)

    cgenff2frc.py --par par_all36_cgenff.prm --top top_all36_cgenff.rtf -o out/CGenFF.frc
    resi2inc.py   --par ... --top ... --resi ACO --name acetone_CGenFF -o out/acetone_CGenFF.inc

* Mixing: Arithmetic distance (Rmin), Geometric energy (CHARMM / Lorentz-Berthelot).
* Urey-Bradley angles are written as `UreyBradley theta0 ktheta s0 kub` with
  raw CHARMM ktheta and kub; Bend/BondForceConstantScaling (2.0) is applied to
  them on reading.
* Impropers (harmonic, central atom listed first) become `Harmonic d0 180.0` (V = d0/2 (phi-180)^2,
  d0 = 2 K g^2 in kcal/mol/rad^2, written per deg^2); g = d(psi_CHARMM)/d(phi_OpenMD)
  is computed numerically. Valid for the satellite order (B, D, C) that resi2inc.py writes for a CHARMM
  improper (A B C D).  Without an explicit `satellites()`, OpenMD takes them in order of
  atom index, which can change the energy (by 10% for acetone at psi = 14 deg).  The harmonic form follows CHARMM's K psi^2 at large out-of-plane
  distortion (within ~8% at psi = 32 deg for acetone); the bounded
  `ImproperCosine K' 2 180` form (K' = K g^2 / 2, `--improper-form cosine`) is
  37% low there.
* 19 types (CG331, CG321, OG2D3, ...) have separate 1-4 LJ values in CGenFF;
  they are written as `epsilon14 sigma14` columns (see below) with vdW-14-scale 1.0.
* Charges are residue-specific: ChargeAtomTypes are set to zero; `.inc` should override `charge()`.

## GAFF2 and Amber19 from AmberTools
Parameters for gaff2 are [distributed in AmberTools26](https://ambermd.org/GetAmber.php#ambertools).

    gaff2dat2frc.py --dat gaff2.dat -o out/Gaff2.frc

* Torsions: the .frc stores PK/IDIVF (AMBER energy (PK/IDIVF)(1+cos(PN phi-PHASE)));
  see https://ambermd.org/FileFormats.php.  IDIVF != 1 is mostly used with X-b-c-X
  entries, but gaff2.dat 2.2.30 also has it on explicit four-type entries.
* Impropers: AMBER PK(1+cos(2phi-180)) = 2 PK sin^2(phi); In OpenMD, AmberImproper is
  v2 sin^2(phi), so v2 = 2 PK (`--improper-scale`).
* Atom types fall back only to their element (AMBER exact-then-wildcard precedence).

    amberdat2frc.py --dat parm19.dat -o out/Amber19.frc --name Amber19

(same engine as gaff2dat2frc.py; handles LJ equivalence lines and drops parameters that
mention undefined types such as CJ).  Generic Amber types only: residue charges are not in
parm19.dat, so override charges in molecular definitions in .inc  files.

## SPICA

    spica2frc.py --prm spica_protein_v2.prm -o SPICA.frc

Converts the coarse-grained SPICA force field (the successor to SDK) from the file at
https://www.spica-ff.org/forcefield.html.  See the header of `SPICA.frc` for how to run
it, and the docstring of the script for the conversion rules.  It adds no water models:
SPICA has its own water bead.

## Molecules from LigParGen

    ligpargen2inc.py --rtf meoh.rtf --prm meoh.prm --frc OPLS-AA.frc \
        --map O800=O154 C801=C157 H802=H140 H803=H140 H804=H140 H805=H155 \
        --name methanol -o methanol.inc

Compares every term of the molecule with the one OpenMD will use from the `.frc`,
including those that come from a base type or a wildcard entry.

## --drop-zero-lj

All converters except `spica2frc.py` accept `--drop-zero-lj`, which omits atom types with epsilon = 0 and sigma < 0.01 A
from LennardJonesAtomTypes (a comment lists them).  Energies are unchanged (epsilon = 0 gives no LJ
interaction under any mixing rule), but OpenMD's hydrodynamics ShapeBuilder then falls back to element
vdW radii for those atoms, and extra-point (EP) types cause a fatal error there; the converters warn
about EP removal.  Do not use this option if a NonBondedInteractions override names a dropped type.
The .frc files in the OpenMD distribution were generated with this option on; omit this option to keep the entries.


## Per-type 1-4 Lennard-Jones (CGenFF)

`cgenff2frc.py` writes optional `epsilon14 sigma14` columns on
`LennardJonesAtomTypes` lines for the 19 CGenFF types that define separate
1-4 values (`--no-lj14` disables this). The line format is

    type  epsilon  sigma  [epsilon14 sigma14]  [soft]

OpenMD uses these values for topological distance 3 pairs.  Keep `vdW-14-scale 1.0` in the Options block so the 1-4 pair list is built.
Explicit `NonBondedInteractions` overrides apply to all separations.

## Water models

Every generator except `spica2frc.py` appends the point-charge water models of `Water.frc`
(TIP3P, TIP3P-FB, TIP4P, TIP4P-Ice, TIP4P-2005, TIP4P-Ew, TIP4P-FB, TIP5P,
TIP5P-E, SPCE, SPC, SPC-HW, OPC, OPC3, NE6; the SSD models are
skipped).  OpenMD reads a single `.frc`, so the types, charges and LJ
parameters are copied into each generated file, below a
`// ---- water models (Water.frc) ----` banner, and the support base types
(`D`, `EP`, `LP`) are added when needed.

* `Water.frc` is looked up next to the scripts, then in the directory above them
  (`forceFields/` in the OpenMD source); use `--water-frc PATH` to
  point elsewhere and `--no-water` to leave the models out.
* Water types take the O/H/D masses of the host force field's element, so
  the water base masses match the rest of the file.
* A water type whose name the force field already defines (e.g. Amber
  `OW`/`HW`) is kept as the force field has it, with a warning.
* TIP5P-E has only an O type in `Water.frc`, and types without an LJ line
  (H, EP) have no LJ interaction, exactly as in `Water.frc`.

### Name clashes with base types

OpenMD keeps BaseAtomTypes and AtomTypes in one namespace and ignores an
atom type named like a base type ("duplicate atom type"), after which its
LJ and charge lines attach to the base type.  Amber (`C H N O P S F Cl Br I
Zn`) and the GROMACS OPLS-AA/M `H` clash with the element base types.
The generators now append `_` to these types (`C_`, `H_`, ...) in every
section, and print a warning listing the renamed types. 

Amber's massless lone-pair type `EP` and every bond, angle and torsion that
uses it are dropped from `Amber19.frc` (see note 10 in its header; use
`--keep-ep` to keep them): OpenMD cannot currently position a massless site with
bond/angle terms, and the name would clash with the water `EP` base type.

## OPLS-AA.frc: OPLS-AA with OPLS-AA/M (protein and RNA) in one file

    python3 gromacs2frc.py --ff-dir oplsaam.ff --layered --name OPLS-AA \
        --charmm-par par_opls_aam.inp par_opls_aam_rna-v3.inp \
        --charmm-top top_opls_aam.inp top_opls_aam_na.inp -o OPLS-AA.frc

The GROMACS bond_type is written as an intermediate atom type:

    opls_135 -> CT -> C     OPLS-AA: charge and LJ on opls_135, bonded on CT
    C135     -> CT -> C     OPLS-AA/M: own charge, LJ and bonded terms, then CT's

* Charges of the OPLS-AA/M types come from the CHARMM topology files (the
  opls_NNN charge for the few types those lack).  Two types have two values:
  C157 (0.145; C5' of nucleotides -0.085) and O6934 (-0.54; O5' of
  di/triphosphates -0.655).  Without the --charmm options they are 0.0 and
  there are no RNA types.
* RNA types take the class of the OPLS-AA type with the same number, after
  checking that the LJ parameters agree; `RNA_PARENTS` lists the 12 assigned
  by hand (e.g. C931 is C1' of the sugar, but opls_931 is an alkyne carbon).
* `--strict` gives OPLS-AA/M types no OPLS-AA fallback.  No standard residue
  or RNA nucleotide needs the fallback; the zwitterion and neutral-amine
  terminal types always use their class.
* Impropers of OPLS-AA are macros in `ffbonded.itp`; `MACRO_IMPROPERS` in
  `gromacs2frc.py` assigns them by the class of the central atom.
* OpenMD looks for an improper at every atom with three bonds, so uracil in RNA gets
  all six (as in the published UTP residue; the published URA residue lists only two).
* The `dih_*` macros, OPLS and CHARMM water, CHARMM ions and GB/SA parameters
  are not included.

## LJ types with sigma = 0

OpenMD stops on a LennardJonesAtomTypes entry with sigma = 0, which OPLS uses
for H on O, N and S.  Such entries are now always left out (no LJ interaction),
with or without `--drop-zero-lj`.

## Order of wildcard entries

Torsions and inversions are written with the fewest wildcards first (e.g.
GAFF2 carboxylates: `c X o o` before `c X X o`).  OpenMD ranks matches by how specific
they are and uses file order only to break ties, so this is for the reader.
