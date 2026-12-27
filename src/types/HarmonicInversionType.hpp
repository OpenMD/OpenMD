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

#ifndef TYPES_HARMONICINVERSIONTYPE_HPP
#define TYPES_HARMONICINVERSIONTYPE_HPP

#if defined(_MSC_VER)
#define copysign _copysign
#endif

#include <cmath>

#include "utils/Constants.hpp"

namespace OpenMD {

  /**
 * @class HarmonicInversionType
 * This inversion potential has the form:
 *
 *  \f[
       V_{inv} = \frac{d_0}{2} \left(\phi - \phi_0\right)^2
     \f]
 *
 * where phi is signed, and the difference is wrapped into [-pi, pi].
 */
  class HarmonicInversionType : public InversionType {
  public:
    HarmonicInversionType(RealType d0, RealType phi0) :
        InversionType(), d0_(d0), phi0_(phi0) {}

    virtual void calcForce(RealType phi, RealType& V, RealType& dVdPhi) {
      // shortest way around the circle, so that phi = -179 and phi0 = 180 are
      // one degree apart:
      RealType dp = std::remainder(phi - phi0_, 2.0 * Constants::PI);

      V      = 0.5 * d0_ * dp * dp;
      dVdPhi = d0_ * dp;
    }

    virtual InversionKey getKey() { return itAngle; }

    // even in phi only when phi0 is a multiple of 180 degrees:
    virtual bool isHanded() {
      return d0_ != 0.0 && std::fabs(std::sin(phi0_)) > 1.0E-6;
    }
    friend std::ostream& operator<<(std::ostream& os,
                                    HarmonicInversionType& ttt);

  private:
    RealType d0_;
    RealType phi0_;
  };

  std::ostream& operator<<(std::ostream& os, HarmonicInversionType& hit) {
    os << "This HarmonicInversionType has below form:" << std::endl;
    os << hit.d0_ << "*(phi - " << hit.phi0_ << ")/2" << std::endl;
    return os;
  }

}  // namespace OpenMD

#endif  // TYPES_HARMONICINVERSIONTYPE_HPP
