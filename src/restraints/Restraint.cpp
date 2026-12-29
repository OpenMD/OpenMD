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

#include "restraints/Restraint.hpp"

#include <cmath>

#include "utils/Constants.hpp"

namespace OpenMD {

  Vector3d Restraint::calcOrientationalRestraint(Quat4d q) {
    // The rotation is decomposed as q = Qtwist * Qswing.  The swing is a
    // rotation by an angle theta around an axis n = (cos phi, sin phi, 0),
    // so that (swingX, swingY) = theta * n, and the twist is a rotation
    // around z.
    //
    // For an infinitesimal rotation, w, around the body-fixed axes, with
    // m = (-sin phi, cos phi, 0):
    //
    //   d(twist) = w.z + tan(theta/2) (m.w)
    //   d(swing) = n (n.w) + m [ theta cot(theta) (m.w) - theta w.z ]
    //
    // The torque around the body-fixed axes is -dV/dw, so a restraint on one
    // angle generally exerts a torque around all three axes.

    RealType twist, swingX, swingY;
    q.toTwistSwing(twist, swingX, swingY);

    RealType dVdTwist(0.0), dVdSwingX(0.0), dVdSwingY(0.0);

    if (restType_ & rtTwist) {
      // use the nearest periodic image of the restrained twist angle:
      RealType dTwist = twist - twist0_;
      dTwist -= 2.0 * Constants::PI * std::round(dTwist / (2.0 * Constants::PI));
      RealType p = 0.5 * kTwist_ * dTwist * dTwist;
      dVdTwist   = kTwist_ * dTwist;
      pot_ += p;
      if (printRest_) restInfo_[rtTwist] = std::make_pair(twist, p);
    }

    if (restType_ & rtSwingX) {
      RealType dSwingX = swingX - swingX0_;
      RealType p       = 0.5 * kSwingX_ * dSwingX * dSwingX;
      dVdSwingX        = kSwingX_ * dSwingX;
      pot_ += p;
      if (printRest_) restInfo_[rtSwingX] = std::make_pair(swingX, p);
    }

    if (restType_ & rtSwingY) {
      RealType dSwingY = swingY - swingY0_;
      RealType p       = 0.5 * kSwingY_ * dSwingY * dSwingY;
      dVdSwingY        = kSwingY_ * dSwingY;
      pot_ += p;
      if (printRest_) restInfo_[rtSwingY] = std::make_pair(swingY, p);
    }

    RealType theta = std::sqrt(swingX * swingX + swingY * swingY);

    // With no swing, the swing axes are the body-fixed x and y axes:
    if (theta < 1.0e-6)
      return Vector3d(-dVdSwingX, -dVdSwingY, -dVdTwist);

    Vector3d n(swingX / theta, swingY / theta, 0.0);
    Vector3d m(-n.y(), n.x(), 0.0);

    RealType dVdn = dVdSwingX * n.x() + dVdSwingY * n.y();
    RealType dVdm = dVdSwingX * m.x() + dVdSwingY * m.y();

    Vector3d tBody = -dVdn * n;
    tBody -= (dVdTwist - theta * dVdm) * V3Z;

    // The twist angle and the direction of the swing are both undefined
    // when the swing is exactly 180 degrees:
    if (Constants::PI - theta > 1.0e-6)
      tBody -= (dVdTwist * std::tan(0.5 * theta) +
                dVdm * theta / std::tan(theta)) *
               m;

    return tBody;
  }
}  // namespace OpenMD
