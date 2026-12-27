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

/**
 * @file TorsionType.hpp
 * @author teng lin
 * @date  11/16/2004
 * @version 1.0
 */

#ifndef TYPES_IMPROPERCOSINEINVERSIONTYPE_HPP
#define TYPES_IMPROPERCOSINEINVERSIONTYPE_HPP

#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>

#include "types/InversionType.hpp"
#include "types/PolynomialInversionType.hpp"

namespace OpenMD {

  struct ImproperCosineInversionParameter {
    RealType kchi;
    int n;
    RealType delta;
  };

  class LessThanPeriodicityFunctor {
  public:
    bool operator()(const ImproperCosineInversionParameter& p1,
                    const ImproperCosineInversionParameter& p2) {
      return p1.n < p2.n;
    }
  };

  /**
   * @class ImproperCosineInversionType ImproperCosineInversionType.hpp
   * "types/ImproperCosineInversionType.hpp"
   *
   * \f[ V(\phi) = \sum_n K_n \left( 1 + \cos(n \phi - \delta_n) \right) \f]
   *
   * With \f$ \cos(n \phi) = T_n(\cos \phi) \f$ and
   * \f$ \sin(n \phi) = U_{n-1}(\cos \phi) \sin \phi \f$, this is
   *
   * \f[ V(\phi) = \sum_n K_n + \sum_n K_n \cos(\delta_n) T_n(\cos \phi)
   *   + \sin \phi \sum_n K_n \sin(\delta_n) U_{n-1}(\cos \phi) \f]
   *
   * The base class polynomial holds the first two sums.
   */
  class ImproperCosineInversionType : public PolynomialInversionType {
  public:
    ImproperCosineInversionType(
        std::vector<ImproperCosineInversionParameter>& parameters);

    /** Assumes phi is in [0, pi]. */
    virtual void calcForce(RealType cosPhi, RealType& V, RealType& dVdCosPhi);
    /** Uses the sign of phi, which matters when delta is not 0 or 180. */
    virtual void calcForce(RealType cosPhi, RealType sinPhi, RealType& V,
                           RealType& dVdCosPhi);
    virtual bool isHanded() { return handed_; }

  private:
    DoublePolynomial U_;
    bool handed_;
  };
}  // namespace OpenMD

#endif  // TYPES_IMPROPERCOSINEINVERSIONTYPE_HPP
