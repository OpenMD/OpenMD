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
 * @file InversionType.hpp
 * @author    tlin
 * @date  11/01/2004
 * @version 1.0
 */

#ifndef TYPES_INVERSIONTYPE_HPP
#define TYPES_INVERSIONTYPE_HPP

#include <config.h>

#include <string>
#include <vector>

namespace OpenMD {

  enum InversionKey {
    itAngle,
    itCosAngle
    // itHeight,
    // itUmbrella
  };

  /**
   * Which line the two planes of the inversion angle share.  For a central atom
   * A with satellites B, C, and D (in that order):
   */
  enum InversionHinge {
    ihCentralAtom, /**< the A-D bond: dihedral B - A - D - C, planar at 180 */
    ihSatellites   /**< the B..C line: dihedral A - B - C - D, planar at 0 */
  };

  /**
   * @class InversionType InversionType.hpp "types/InversionType.hpp"
   */
  class InversionType {
  public:
    virtual ~InversionType() {}

    virtual void calcForce(RealType cosPhi, RealType& V,
                           RealType& dVdCosPhi) = 0;

    /**
     * Handed version for itCosAngle inversions that are not even functions of
     * phi.  Only the sign of sinPhi is used.  Even potentials ignore it.
     */
    virtual void calcForce(RealType cosPhi, RealType /*sinPhi*/, RealType& V,
                           RealType& dVdCosPhi) {
      calcForce(cosPhi, V, dVdCosPhi);
    }
    virtual InversionKey getKey() = 0;

    /**
     * True if V(phi) != V(-phi).  Swapping two satellites changes the sign of
     * phi, so the order of the satellites matters for these inversions.
     */
    virtual bool isHanded() { return false; }

    virtual InversionHinge getHinge() { return ihCentralAtom; }

    /** The satellite types, in the order of the force field entry. */
    void setSatelliteTypes(const std::vector<std::string>& types) {
      satelliteTypes_ = types;
    }
    const std::vector<std::string>& getSatelliteTypes() const {
      return satelliteTypes_;
    }

  private:
    std::vector<std::string> satelliteTypes_;
  };
}  // namespace OpenMD

#endif  // TYPES_INVERSIONTYPE_HPP
