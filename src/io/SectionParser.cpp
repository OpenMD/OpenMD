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

#include "io/SectionParser.hpp"

#include <algorithm>
#include <iomanip>
#include <sstream>

#include "utils/Trim.hpp"
#include "utils/simError.h"

namespace OpenMD {

  void SectionParser::parse(std::istream& input, ForceField& ff, int lineNo) {
    const int bufferSize = 65535;
    char buffer[bufferSize];
    std::string line, filteredLine;

    seen_.clear();
    notes_.clear();

    while (input.getline(buffer, bufferSize)) {
      ++lineNo;
      line = Utils::trimLeftCopy(buffer);
      // a line begins with "//" is comment
      // let's also call lines starting with # and ! as comments
      if (isEndSection(stripComments(line))) {
        break;
      } else if (line.empty() ||
                 (line.size() >= 2 && line[0] == '/' && line[1] == '/') ||
                 (line.size() >= 1 && line[0] == '#') ||
                 (line.size() >= 1 && line[0] == '!')) {
        continue;
      } else {
        filteredLine = stripComments(line);
        if (isUnusedDuplicate(filteredLine, lineNo)) continue;

        try {
          parseLine(ff, filteredLine, lineNo);
        } catch (OpenMDException& e) {
          snprintf(painCave.errMsg, MAX_SIM_ERROR_MSG_LENGTH,
                   "%s section of the force field, line %d: %s\n\t%s\n",
                   sectionName_.c_str(), lineNo, e.what(),
                   filteredLine.c_str());
          painCave.severity = OPENMD_ERROR;
          painCave.isFatal  = 1;
          simError();
        }
      }
    }

    printNotes();
  }

  bool SectionParser::isUnusedDuplicate(const std::string& line, int lineNo) {
    if (duplicateRule_ == duplicatesNotChecked) return false;

    StringTokenizer tokenizer(line);
    std::vector<std::string> tokens = tokenizer.getAllTokens();
    std::size_t nKeys               = static_cast<std::size_t>(nKeys_);
    if (tokens.size() <= nKeys) return false;  // parseLine will complain

    std::vector<std::string> names(tokens.begin(), tokens.begin() + nKeys);
    std::string label, key, values;
    for (const std::string& name : names)
      label += (label.empty() ? "" : " ") + name;

    // A B C is the same interaction as C B A:
    std::vector<std::string> reversed(names.rbegin(), names.rend());
    for (const std::string& name :
         reversible_ ? std::min(names, reversed) : names)
      key += name + " ";

    // compare numbers by value, so that 1.0 is the same as 1.00
    for (std::size_t i = nKeys; i < tokens.size(); ++i) {
      double x;
      std::ostringstream oss;
      if (ParameterTokenizer::convert(tokens[i], x))
        oss << std::setprecision(12) << x;
      else
        oss << tokens[i];
      values += oss.str() + " ";
    }

    auto ret = seen_.insert({key, {lineNo, values}});
    if (ret.second) return false;

    std::pair<int, std::string>& earlier = ret.first->second;
    if (earlier.second != values) {
      addNote(lineNo,
              label + " has different values on line " +
                  std::to_string(earlier.first) + "; using line " +
                  std::to_string(duplicateRule_ == firstIsUsed ? earlier.first :
                                                                 lineNo));
    }
    if (duplicateRule_ == firstIsUsed) return true;

    earlier = {lineNo, values};
    return false;
  }

  void SectionParser::addNote(int lineNo, const std::string& note) {
    notes_.push_back("line " + std::to_string(lineNo) + ": " + note);
  }

  void SectionParser::checkForExtraValues(const std::string& unused,
                                          int lineNo) {
    StringTokenizer tokenizer(unused);
    std::string extra;
    while (tokenizer.hasMoreTokens())
      extra += " " + tokenizer.nextToken();
    if (!extra.empty()) addNote(lineNo, "extra values ignored:" + extra);
  }

  void SectionParser::printNotes() {
    if (notes_.empty()) return;

    const std::size_t maxNotes = 10;
    std::string message =
        "Check the " + sectionName_ + " section of the force field:\n";
    for (std::size_t i = 0; i < notes_.size() && i < maxNotes; ++i)
      message += "\t" + notes_[i] + "\n";
    if (notes_.size() > maxNotes)
      message +=
          "\t... and " + std::to_string(notes_.size() - maxNotes) + " more\n";

    snprintf(painCave.errMsg, MAX_SIM_ERROR_MSG_LENGTH, "%s", message.c_str());
    painCave.severity = OPENMD_WARNING;
    painCave.isFatal  = 0;
    simError();
  }

  std::string SectionParser::stripComments(const std::string& line) {
    unsigned int n = line.length();
    std::string res;

    // Flags to indicate that single line and multpile line comments
    // have started or not.
    bool s_cmt = false;
    bool m_cmt = false;

    // Traverse the line
    for (unsigned int i = 0; i < n; i++) {
      // If single line comment flag is on, then check for end of it
      if (s_cmt == true && line[i] == '\n') s_cmt = false;

      // If multiple line comment is on, then check for end of it
      else if (m_cmt == true && line[i] == '*' && line[i + 1] == '/')
        m_cmt = false, i++;

      // If this character is in a comment, ignore it
      else if (s_cmt || m_cmt)
        continue;

      // Check for beginning of comments and set the approproate flags
      else if ((line[i] == '/' && line[i + 1] == '/') || (line[i] == '#'))
        s_cmt = true, i++;
      else if (line[i] == '/' && line[i + 1] == '*')
        m_cmt = true, i++;

      // If current character is a non-comment character, append it to res
      else
        res += line[i];
    }
    return res;
  }

  bool SectionParser::isEndSection(const std::string& line) {
    StringTokenizer tokenizer(line);

    if (tokenizer.countTokens() >= 2) {
      std::string keyword = tokenizer.nextToken();

      if (keyword != "end") { return false; }

      std::string section = tokenizer.nextToken();
      if (section == sectionName_) {
        return true;
      } else {
        return false;
      }

    } else {
      return false;
    }
  }

}  // namespace OpenMD
