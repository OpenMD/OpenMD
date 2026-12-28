#ifndef _ACETONE_GAFF2_INC_
#define _ACETONE_GAFF2_INC_

// acetone for forceFieldFileName = "gaff2.frc";
// Types: GAFF2.  GAFF2 has no charges of its own; these are AM1-BCC charges from
// FreeSolv (mobley_3867265, https://github.com/MobleyLab/FreeSolv).
// 0.0002 was taken off the carbonyl carbon to make the molecule neutral.
// The satellites give the AMBER improper c3-c3-c-o.

molecule {
  name = "acetone";

  atom[0] { type = "c"; charge(0.5634); position(0.0000, 0.0000, 0.0000); }  // C
  atom[1] { type = "o"; charge(-0.5358); position(0.0000, 0.0000, 1.2200); }  // O
  atom[2] { type = "c3"; charge(-0.2028); position(1.2932, 0.0000, -0.7987); }  // CA
  atom[3] { type = "c3"; charge(-0.2028); position(-1.2932, 0.0000, -0.7987); }  // CB
  atom[4] { type = "hc"; charge(0.0630); position(2.1486, 0.0000, -0.1232); }  // HA1
  atom[5] { type = "hc"; charge(0.0630); position(1.3413, 0.8870, -1.4303); }  // HA2
  atom[6] { type = "hc"; charge(0.0630); position(1.3413, -0.8870, -1.4303); }  // HA3
  atom[7] { type = "hc"; charge(0.0630); position(-2.1486, 0.0000, -0.1232); }  // HB1
  atom[8] { type = "hc"; charge(0.0630); position(-1.3413, -0.8870, -1.4303); }  // HB2
  atom[9] { type = "hc"; charge(0.0630); position(-1.3413, 0.8870, -1.4303); }  // HB3

  bond[0] { members(0, 1); }  // C-O
  bond[1] { members(0, 2); }  // C-CA
  bond[2] { members(0, 3); }  // C-CB
  bond[3] { members(2, 4); }  // CA-HA1
  bond[4] { members(2, 5); }  // CA-HA2
  bond[5] { members(2, 6); }  // CA-HA3
  bond[6] { members(3, 7); }  // CB-HB1
  bond[7] { members(3, 8); }  // CB-HB2
  bond[8] { members(3, 9); }  // CB-HB3

  inversion[0] { center(0); satellites(1, 2, 3); }  // C; O CA CB
}

#endif
