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

#include "io/LennardJonesAtomTypesSectionParser.hpp"

#include <cstdlib>

#include "brains/ForceField.hpp"
#include "io/ForceFieldOptions.hpp"
#include "types/LennardJonesAdapter.hpp"
#include "utils/simError.h"

namespace OpenMD {

  LennardJonesAtomTypesSectionParser::LennardJonesAtomTypesSectionParser(
      ForceFieldOptions& options) :
      options_(options) {
    setSectionName("LennardJonesAtomTypes");
  }

  void LennardJonesAtomTypesSectionParser::parseLine(ForceField& ff,
                                                     const std::string& line,
                                                     int lineNo) {
    ParameterTokenizer tokenizer(line);
    int nTokens = tokenizer.countTokens();

    // in LennardJonesAtomTypesSectionParser, a line at least contains 3 tokens
    // atomTypeName, epsilon and sigma
    if (nTokens < 3) {
      snprintf(painCave.errMsg, MAX_SIM_ERROR_MSG_LENGTH,
               "LennardJonesAtomTypesSectionParser Error: Not enough tokens at "
               "line %d\n",
               lineNo);
      painCave.isFatal = 1;
      simError();
    } else {
      std::string atomTypeName = tokenizer.nextToken();
      AtomType* atomType       = ff.getAtomType(atomTypeName);

      if (atomType != NULL) {
        RealType epsilon = tokenizer.nextTokenAsDouble();
        RealType sigma   = tokenizer.nextTokenAsDouble();
        bool isSoft      = false;
        bool haveOneFour = false;
        RealType epsilon14 = 0.0;
        RealType sigma14   = 0.0;

        epsilon *= options_.getEnergyUnitScaling();
        // sigma may have been given as the distance of the minimum:
        RealType dus = options_.getDistanceUnitScaling() *
                       options_.getDistanceTypeScaling();
        sigma *= dus;

        // Optional trailing fields:
        //   [epsilon14 sigma14] [soft]
        // where epsilon14 and sigma14 are separate Lennard-Jones parameters
        // for 1-4 pairs (e.g. CHARMM / CGenFF), in the same units as epsilon
        // and sigma.

        if (tokenizer.hasMoreTokens()) {
          std::string tok = tokenizer.nextToken();
          if (tok == "soft") {
            isSoft = true;
          } else {
            // A number starts an (epsilon14 sigma14) pair.  Any other word is
            // ignored, with a warning.
            double eps14v;
            if (!ParameterTokenizer::convert(tok, eps14v)) {
              checkForExtraValues(tok, lineNo);
            } else {
              if (!tokenizer.hasMoreTokens()) {
                snprintf(painCave.errMsg, MAX_SIM_ERROR_MSG_LENGTH,
                         "LennardJonesAtomTypesSectionParser Error: line %d: "
                         "1-4 parameters need both epsilon14 and sigma14\n",
                         lineNo);
                painCave.isFatal = 1;
                simError();
              }
              epsilon14 = eps14v * options_.getEnergyUnitScaling();
              sigma14     = tokenizer.nextTokenAsDouble() * dus;
              haveOneFour = true;
              if (tokenizer.hasMoreTokens()) {
                std::string pot_type = tokenizer.nextToken();
                if (pot_type == "soft") {
                  isSoft = true;
                } else {
                  checkForExtraValues(pot_type, lineNo);
                }
              }
            }
          }	  
        }
	
	LennardJonesAdapter lj = LennardJonesAdapter(atomType);
        if (haveOneFour) {
          lj.makeLennardJones(sigma, epsilon, isSoft, sigma14, epsilon14);
        } else {
          lj.makeLennardJones(sigma, epsilon, isSoft);
        }
        checkForExtraValues(tokenizer.getRemainingString(), lineNo);

      } else {
        snprintf(
	    painCave.errMsg, MAX_SIM_ERROR_MSG_LENGTH,
            "LennardJonesAtomTypesSectionParser Error: Atom Type [%s] is not "
            "created yet\n",
            atomTypeName.c_str());
        painCave.isFatal = 1;
        simError();
      }
    }
  }

}  // namespace OpenMD
