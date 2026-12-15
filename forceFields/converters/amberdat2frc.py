#!/usr/bin/env python3
"""amberdat2frc.py -- AMBER parm*.dat (e.g. parm19.dat) -> OpenMD .frc

Same conversion as gaff2dat2frc.py (which handles the identical file format);
only the default name differs.  See that script's docstring for the rules
(PK/IDIVF, AmberImproper v2 = 2 PK, mixing, 1-4 scales).

    amberdat2frc.py --dat parm19.dat -o Amber19.frc --name Amber19
"""
import sys
import gaff2dat2frc

if __name__ == '__main__':
    if '--name' not in sys.argv:
        sys.argv += ['--name', 'Amber']
    gaff2dat2frc.main()
