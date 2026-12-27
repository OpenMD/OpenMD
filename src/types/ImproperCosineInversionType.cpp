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
#include "types/ImproperCosineInversionType.hpp"

#include <config.h>

#include <algorithm>
#include <cmath>

#include "math/ChebyshevT.hpp"
#include "math/ChebyshevU.hpp"

namespace OpenMD {
  ImproperCosineInversionType::ImproperCosineInversionType(
      std::vector<ImproperCosineInversionParameter>& parameters) :
      PolynomialInversionType(),
      handed_(false) {
    std::vector<ImproperCosineInversionParameter>::iterator i;
    i = std::max_element(parameters.begin(), parameters.end(),
                         LessThanPeriodicityFunctor());
    if (i != parameters.end()) {
      int maxPower = i->n;
      ChebyshevT T(maxPower);
      ChebyshevU U(maxPower);

      DoublePolynomial cosPolynomial;
      for (i = parameters.begin(); i != parameters.end(); ++i) {
        // cos(n phi - delta) = cos(n phi) cos(delta) + sin(n phi) sin(delta)
        DoublePolynomial cosTerm = T.getChebyshevPolynomial(i->n);
        cosTerm *= cos(i->delta) * i->kchi;
        cosPolynomial += cosTerm;
        cosPolynomial += i->kchi;

        // sin(delta) is only roundoff for delta = 0 or 180:
        RealType sinDelta = sin(i->delta);
        if (i->n > 0 && i->kchi != 0.0 && fabs(sinDelta) > 1.0E-6) {
          DoublePolynomial sinTerm = U.getChebyshevPolynomial(i->n - 1);
          sinTerm *= sinDelta * i->kchi;
          U_ += sinTerm;
          handed_ = true;
        }
      }
      this->setPolynomial(cosPolynomial);
    }
  }

  void ImproperCosineInversionType::calcForce(RealType cosPhi, RealType& V,
                                              RealType& dVdCosPhi) {
    calcForce(cosPhi, 1.0, V, dVdCosPhi);
  }

  void ImproperCosineInversionType::calcForce(RealType cosPhi, RealType sinPhi,
                                              RealType& V,
                                              RealType& dVdCosPhi) {
    PolynomialInversionType::calcForce(cosPhi, V, dVdCosPhi);
    if (!handed_) return;

    // only the sign of the incoming sinPhi is used:
    sinPhi = copysign(sqrt(1.0 - cosPhi * cosPhi), sinPhi);

    // trick to avoid divergence in angles near 0 and pi:
    if (fabs(sinPhi) < 1.0E-6) { sinPhi = copysign(1.0E-6, sinPhi); }

    V += U_.evaluate(cosPhi) * sinPhi;
    dVdCosPhi += U_.evaluateDerivative(cosPhi) * sinPhi;
    dVdCosPhi -= U_.evaluate(cosPhi) * cosPhi / sinPhi;
  }
}  // namespace OpenMD
