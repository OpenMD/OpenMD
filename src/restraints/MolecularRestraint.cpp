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

#include "restraints/MolecularRestraint.hpp"

#include <utility>

#include "math/SVD.hpp"
#include "math/SquareMatrix3.hpp"

// using namespace JAMA;

namespace OpenMD {

  void MolecularRestraint::calcForce(std::vector<Vector3d> struc,
                                     Vector3d molCom) {
    assert(struc.size() == ref_.size());

    std::vector<Vector3d>::iterator it;

    // clear out initial values:
    pot_ = 0.0;
    for (it = forces_.begin(); it != forces_.end(); ++it)
      (*it) = 0.0;

    // The displacements are functions of the molecular center of mass, so
    // each integrable object gets a mass-weighted share of the total force:
    Vector3d comForce(0.0);

    if (restType_ & rtDisplacement) {
      Vector3d del = molCom - refCom_;

      RealType r = del.length();
      RealType p = 0.5 * kDisp_ * r * r;

      pot_ += p;

      if (printRest_) restInfo_[rtDisplacement] = std::make_pair(r, p);

      comForce += -kDisp_ * del;
    }
    
    if (restType_ & rtDisplacementX) {
      Vector3d del = molCom - refCom_;

      RealType r = del.x();
      RealType p = 0.5 * kDispX_ * r * r;

      pot_ += p;

      if (printRest_) restInfo_[rtDisplacementX] = std::make_pair(r, p);

      comForce += -kDispX_ * r * V3X;
    }

    if (restType_ & rtDisplacementY) {
      Vector3d del = molCom - refCom_;

      RealType r = del.y();
      RealType p = 0.5 * kDispY_ * r * r;

      pot_ += p;

      if (printRest_) restInfo_[rtDisplacementY] = std::make_pair(r, p);

      comForce += -kDispY_ * r * V3Y;
    }

    if (restType_ & rtDisplacementZ) {
      Vector3d del = molCom - refCom_;

      RealType r = del.z();
      RealType p = 0.5 * kDispZ_ * r * r;

      pot_ += p;

      if (printRest_) restInfo_[rtDisplacementZ] = std::make_pair(r, p);

      comForce += -kDispZ_ * r * V3Z;
    }
    
    if (restType_ & rtAbsoluteZ) {
      RealType r   = molCom(2) - posZ0_;
      RealType p   = 0.5 * kAbs_ * r * r;
      Vector3d frc = Vector3d(0.0, 0.0, -kAbs_ * r);

      pot_ += p;

      if (printRest_) restInfo_[rtAbsoluteZ] = std::make_pair(r, p);

      comForce += frc;
    }

    for (unsigned int n = 0; n < forces_.size(); n++)
      forces_[n] += massFraction_[n] * comForce * scaleFactor_;

    if (isOrientational() && canRestrainOrientation()) {
      Mat3x3d R(0.0);

      for (unsigned int n = 0; n < struc.size(); n++) {
        /*
         * First migrate the center of mass:
         */
        struc[n] -= molCom;

        /*
         * correlation matrix R:
         *   R(i,j) = sum(over n): y(n,i) * x(n,j)
         *   where x(n) and y(n) are two vector sets
         */

        R += outProduct(struc[n], ref_[n]);
      }

      // SVD class uses dynamic matrices, so we must wrap the correlation
      // matrix before calling SVD and then unwrap the results into Mat3x3d
      // and Vector3d before we use them.

      DynamicRectMatrix<RealType> Rtmp(3, 3, 0.0);
      DynamicRectMatrix<RealType> vtmp(3, 3);
      DynamicVector<RealType> stmp(3);
      DynamicRectMatrix<RealType> wtmp(3, 3);

      Rtmp.setSubMatrix(0, 0, R);

      // Heavy lifting goes here:

      JAMA::SVD<RealType> svd(Rtmp);

      svd.getU(vtmp);
      svd.getSingularValues(stmp);
      svd.getV(wtmp);

      Mat3x3d v;
      Vector3d s;
      Mat3x3d w;

      vtmp.getSubMatrix(0, 0, v);
      stmp.getSubVector(0, s);
      wtmp.getSubMatrix(0, 0, w);

      // If the best fit is a reflection, the best proper rotation is found
      // by reversing the singular vector with the smallest singular value
      // (the last column of v).  Planar molecules can always end up here.
      bool is_reflection = (v.determinant() * w.determinant()) < 0.0;

      if (is_reflection) {
        v(0, 2) = -v(0, 2);
        v(1, 2) = -v(1, 2);
        v(2, 2) = -v(2, 2);
        s[2]    = -s[2];
      }

      // Atrans rotates the reference structure onto the current structure:
      RotMat3x3d Atrans = v * w.transpose();
      RotMat3x3d A      = Atrans.transpose();

      Vector3d tBody = calcOrientationalRestraint(A.toQuaternion());

      // Convert the torque to forces using the derivative of the best-fit
      // rotation with respect to the positions.  If the positions change by
      // dy, the best-fit rotation changes by
      //
      //   w = P^(-1) sum_n x_n X (A dy_n)
      //
      // where P = tr(S) - S, and S = A R is symmetric, with eigenvalues s
      // and eigenvectors in the columns of w.

      Vector3d tw = w.transpose() * tBody;
      tw[0] /= (s[1] + s[2]);
      tw[1] /= (s[0] + s[2]);
      tw[2] /= (s[0] + s[1]);
      tw = w * tw;

      std::vector<Vector3d> f(ref_.size());
      Vector3d fTot(0.0);

      for (unsigned int n = 0; n < ref_.size(); n++) {
        f[n] = Atrans * cross(tw, ref_[n]);
        fTot += f[n];
      }

      // positions are relative to the center of mass, which also moves:
      for (unsigned int n = 0; n < forces_.size(); n++)
        forces_[n] += (f[n] - massFraction_[n] * fTot) * scaleFactor_;
    }
  }

  bool MolecularRestraint::canRestrainOrientation() const {
    // The best-fit rotation is only unique if the reference positions
    // (relative to the center of mass) aren't all parallel to each other.
    for (unsigned int i = 0; i < ref_.size(); i++) {
      for (unsigned int j = i + 1; j < ref_.size(); j++) {
        RealType l2 = ref_[i].lengthSquare() * ref_[j].lengthSquare();
        if (l2 > 1.0e-6 &&
            cross(ref_[i], ref_[j]).lengthSquare() > 1.0e-6 * l2)
          return true;
      }
    }
    return false;
  }
}  // namespace OpenMD
