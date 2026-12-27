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

#ifndef IO_SECTIONPARSER_HPP
#define IO_SECTIONPARSER_HPP

#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "utils/ParameterTokenizer.hpp"
#include "utils/StringTokenizer.hpp"

namespace OpenMD {

  class ForceField;

  /**
   * @class SectionParser SectionParser.hpp "io/SectionParser.hpp"
   * @todo document
   */
  class SectionParser {
  public:
    virtual ~SectionParser() = default;
    void parse(std::istream& input, ForceField& ff, int lineNo);

    const std::string& getSectionName() const { return sectionName_; }
    virtual void validateSection(ForceField&) {}

  protected:
    /**
     * What happens when a second line has the same atom types as an earlier
     * one.  Atom type properties are overwritten, while bonded and nonbonded
     * interactions keep the first.
     */
    enum DuplicateRule { duplicatesNotChecked, firstIsUsed, lastIsUsed };

    void setSectionName(const std::string& sectionName) {
      sectionName_ = sectionName;
    }

    /**
     * How many atom type names start a line, which duplicate is used, and
     * whether A B C means the same thing as C B A.
     */
    void setKeys(int nKeys, DuplicateRule rule, bool reversible = true) {
      nKeys_         = nKeys;
      duplicateRule_ = rule;
      reversible_    = reversible;
    }

    /** Adds a line to the warning printed at the end of the section. */
    void addNote(int lineNo, const std::string& note);

    /** Notes any values at the end of a line that were not used. */
    void checkForExtraValues(const std::string& unused, int lineNo);

  private:
    bool isEndSection(const std::string& line);
    bool isUnusedDuplicate(const std::string& line, int lineNo);
    void printNotes();
    virtual void parseLine(ForceField& ff, const std::string& line,
                           int lineNo) = 0;
    std::string stripComments(const std::string& line);

    std::string sectionName_;
    int nKeys_ {1};
    DuplicateRule duplicateRule_ {lastIsUsed};
    bool reversible_ {true};

    // atom type names, and the line number and values that went with them:
    std::map<std::string, std::pair<int, std::string>> seen_;
    std::vector<std::string> notes_;
  };
}  // namespace OpenMD

#endif  // IO_SECTIONPARSER_HPP
