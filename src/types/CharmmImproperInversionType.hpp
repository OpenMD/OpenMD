/*
 * Copyright (c) 2004-present, The University of Notre Dame. All rights
 * reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from
 *    this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 *
 * SUPPORT OPEN SCIENCE!  If you use OpenMD or its source code in your
 * research, please cite the following paper when you publish your work:
 *
 * [1] Drisko et al., J. Open Source Softw. 9, 7004 (2024).
 *
 * Good starting points for code and simulation methodology are:
 *
 * [2] Meineke, et al., J. Comp. Chem. 26, 252-271 (2005).
 * [3] Fennell & Gezelter, J. Chem. Phys. 124, 234104 (2006).
 * [4] Sun, Lin & Gezelter, J. Chem. Phys. 128, 234107 (2008).
 * [5] Vardeman, Stocker & Gezelter, J. Chem. Theory Comput. 7, 834 (2011).
 * [6] Kuang & Gezelter, Mol. Phys., 110, 691-701 (2012).
 * [7] Lamichhane, Gezelter & Newman, J. Chem. Phys. 141, 134109 (2014).
 * [8] Bhattarai, Newman & Gezelter, Phys. Rev. B 99, 094106 (2019).
 * [9] Drisko & Gezelter, J. Chem. Theory Comput. 20, 4986-4997 (2024).
 */

#ifndef TYPES_CHARMMIMPROPERINVERSIONTYPE_HPP
#define TYPES_CHARMMIMPROPERINVERSIONTYPE_HPP

#include <cmath>

#include "types/InversionType.hpp"
#include "utils/Constants.hpp"

namespace OpenMD {

  /**
   * @class CharmmImproperInversionType
   * The harmonic improper torsion used by CHARMM:
   *
   *  \f[ V = K \left(\psi - \psi_0\right)^2 \f]
   *
   * For a force field entry A B C D, with central atom A, psi is the dihedral
   * angle A - B - C - D.  This is the angle between the ABC and BCD planes, so
   * it is 0 (not 180) when the four atoms are coplanar.  There is no factor of
   * 1/2.  The difference is wrapped into [-pi, pi].
   *
   * D is the only satellite that is not on the hinge between the planes, so
   * the order of the types in the force field entry matters.
   */
  class CharmmImproperInversionType : public InversionType {
  public:
    /** K in kcal / mol / radians^2, psi0 in radians */
    CharmmImproperInversionType(RealType K, RealType psi0) :
        InversionType(), K_(K), psi0_(psi0) {}

    virtual void calcForce(RealType psi, RealType& V, RealType& dVdPsi) {
      RealType dp = std::remainder(psi - psi0_, 2.0 * Constants::PI);

      V      = K_ * dp * dp;
      dVdPsi = 2.0 * K_ * dp;
    }

    virtual InversionKey getKey() { return itAngle; }
    virtual InversionHinge getHinge() { return ihSatellites; }

    // even in psi only when psi0 is a multiple of 180 degrees:
    virtual bool isHanded() {
      return K_ != 0.0 && std::fabs(std::sin(psi0_)) > 1.0E-6;
    }

  private:
    RealType K_;
    RealType psi0_;
  };
}  // namespace OpenMD

#endif  // TYPES_CHARMMIMPROPERINVERSIONTYPE_HPP
