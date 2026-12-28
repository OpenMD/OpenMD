#ifndef _METHANOL_OPLS_INC_
#define _METHANOL_OPLS_INC_

// methanol for forceFieldFileName = "OPLS-AA.frc";
// Types: OPLS-AA/M alcohol (C157, O154, H155, H140).  Charges: the published
// OPLS-AA methanol values, which override the 0.06 default of H140.

molecule {
  name = "methanol";

  atom[0] { type = "C157"; charge(0.1450); position(0.0000, 0.0000, 0.0000); }  // C
  atom[1] { type = "O154"; charge(-0.6830); position(1.4200, 0.0000, 0.0000); }  // O
  atom[2] { type = "H155"; charge(0.4180); position(1.7167, 0.9130, 0.0000); }  // HO
  atom[3] { type = "H140"; charge(0.0400); position(-0.3728, -1.0243, 0.0000); }  // H1
  atom[4] { type = "H140"; charge(0.0400); position(-0.3728, 0.5121, -0.8870); }  // H2
  atom[5] { type = "H140"; charge(0.0400); position(-0.3728, 0.5121, 0.8870); }  // H3

  bond[0] { members(0, 1); }  // C-O
  bond[1] { members(1, 2); }  // O-HO
  bond[2] { members(0, 3); }  // C-H1
  bond[3] { members(0, 4); }  // C-H2
  bond[4] { members(0, 5); }  // C-H3
}

#endif
