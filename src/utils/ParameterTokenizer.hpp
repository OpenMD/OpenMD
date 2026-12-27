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

#ifndef UTILS_PARAMETERTOKENIZER_HPP
#define UTILS_PARAMETERTOKENIZER_HPP

#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include "utils/OpenMDException.hpp"
#include "utils/StringTokenizer.hpp"

namespace OpenMD {

  /**
   * @class ParameterTokenizer ParameterTokenizer.hpp
   * "utils/ParameterTokenizer.hpp"
   *
   * A StringTokenizer for force field parameters.  StringTokenizer turns
   * anything it can't read into 0 (or into the part it can read, so "1,5" is
   * 1).  Here, a token that isn't entirely a number throws an
   * OpenMDException instead.  Fortran exponents (1.0D-3) are allowed.
   */
  class ParameterTokenizer : public StringTokenizer {
  public:
    using StringTokenizer::StringTokenizer;

    RealType nextTokenAsDouble() {
      const std::string token = nextToken();
      double value;
      if (!convert(token, value)) {
        throw OpenMDException("\"" + token + "\" is not a number");
      }
      return value;
    }

    /** Whole numbers only, although they may be written as 6.0 */
    int nextTokenAsInt() {
      const std::string token = nextToken();
      double value;
      if (!convert(token, value) || value != std::floor(value) ||
          std::fabs(value) > std::numeric_limits<int>::max()) {
        throw OpenMDException("\"" + token + "\" is not a whole number");
      }
      return static_cast<int>(value);
    }

    /** Converts the whole string to a finite number, or returns false. */
    static bool convert(std::string token, double& value) {
      for (char& c : token) {
        if (c == 'd' || c == 'D') c = 'e';
      }
      char* end = nullptr;
      value     = std::strtod(token.c_str(), &end);
      return !token.empty() && *end == '\0' && std::isfinite(value);
    }
  };
}  // namespace OpenMD

#endif
