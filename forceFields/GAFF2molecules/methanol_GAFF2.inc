#ifndef _METHANOL_GAFF2_INC_
#define _METHANOL_GAFF2_INC_

// methanol for forceFieldFileName = "gaff2.frc";
// Types: GAFF2.  GAFF2 has no charges of its own; these are AM1-BCC charges from
// FreeSolv (mobley_1636752, https://github.com/MobleyLab/FreeSolv).
// 0.0001 was taken off the carbon charge to make the molecule neutral.

molecule {
  name = "methanol";

  atom[0] { type = "c3"; charge(0.1165); position(0.0000, 0.0000, 0.0000); }  // C
  atom[1] { type = "oh"; charge(-0.5985); position(1.4200, 0.0000, 0.0000); }  // O
  atom[2] { type = "ho"; charge(0.3965); position(1.7167, 0.9130, 0.0000); }  // HO
  atom[3] { type = "h1"; charge(0.0285); position(-0.3728, -1.0243, 0.0000); }  // H1
  atom[4] { type = "h1"; charge(0.0285); position(-0.3728, 0.5121, -0.8870); }  // H2
  atom[5] { type = "h1"; charge(0.0285); position(-0.3728, 0.5121, 0.8870); }  // H3

  bond[0] { members(0, 1); }  // C-O
  bond[1] { members(1, 2); }  // O-HO
  bond[2] { members(0, 3); }  // C-H1
  bond[3] { members(0, 4); }  // C-H2
  bond[4] { members(0, 5); }  // C-H3
}

#endif
