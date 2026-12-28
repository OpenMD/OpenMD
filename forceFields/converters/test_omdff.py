#!/usr/bin/env python3
"""Sanity tests: python3 test_omdff.py"""
import math, unittest
import omdff as O


class T(unittest.TestCase):
    def test_rb_to_opls(self):
        # GROMACS C135 C136 C137 H140: RB 0.628 1.883 0 -2.510 0 0 (kJ/mol)
        terms, _ = O.rb_to_terms([x / 4.184 for x in (0.628, 1.883, 0, -2.510, 0, 0)])
        v = O.terms_to_opls(terms)
        self.assertAlmostEqual(v[2], 0.3, delta=2e-3)   # v3 ~ 0.3 kcal/mol

    def test_rb_matches_direct(self):
        C = [2.301, -1.464, 0.837, -1.674, 0, 0]
        terms, const = O.rb_to_terms(C)
        for phi in range(0, 360, 20):
            psi = math.radians(phi - 180)
            direct = sum(c * math.cos(psi) ** k for k, c in enumerate(C))
            self.assertAlmostEqual(direct, const + O.torsion_value(terms, phi) , places=9)

    def test_opls_charmm_equiv(self):
        t = [(0.65, 1, 0.0), (-0.1, 2, 180.0), (0.1, 3, 0.0)]
        v1, v2, v3 = O.terms_to_opls(t)
        for phi in range(0, 360, 30):
            p = math.radians(phi)
            opls = v1/2*(1+math.cos(p)) + v2/2*(1-math.cos(2*p)) + v3/2*(1+math.cos(3*p))
            self.assertAlmostEqual(opls, O.torsion_value(t, phi), places=9)

    def test_charmm_improper_keeps_satellite_order(self):
        ff = O.ForceField('t')
        t = O.CharmmImproper(70.0, 0.0, ('CT', 'OS', 'O'))
        ff.set_inversion('C', t.sats, t)
        # B and C exchanged: the same improper;  another D: a different one
        ff.set_inversion('C', ('OS', 'CT', 'O'), t._replace(sats=('OS', 'CT', 'O')))
        self.assertEqual(len(ff.warnings), 0)
        ff.set_inversion('C', ('CT', 'O', 'OS'), t._replace(sats=('CT', 'O', 'OS')))
        self.assertEqual(len(ff.warnings), 1)
        self.assertEqual(ff.inversions[O.inversion_key('C', t.sats)][0].sats[2], 'O')

    def test_n4_not_opls(self):
        self.assertIsNone(O.terms_to_opls([(0.1, 4, 180.0)]))


if __name__ == '__main__':
    unittest.main()
