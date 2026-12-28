
#include "antlr4-runtime.h"
#include "utils/StringUtils.hpp"
#include "omdParser/FilenameObserver.hpp"


// Generated from OMD.g4 by ANTLR 4.13.2

#pragma once


#include "antlr4-runtime.h"




class  OMDLexer : public antlr4::Lexer {
public:
  enum {
    TRUE = 1, FALSE = 2, COMPONENT = 3, MOLECULE = 4, ZCONSTRAINT = 5, RESTRAINT = 6, 
    ATOM = 7, BOND = 8, BEND = 9, TORSION = 10, INVERSION = 11, RIGIDBODY = 12, 
    CUTOFFGROUP = 13, CONSTRAINT = 14, DISTANCE = 15, FRAGMENT = 16, SEQUENCE = 17, 
    MEMBERS = 18, CENTER = 19, SATELLITES = 20, POSITION = 21, ORIENTATION = 22, 
    FLUCQ = 23, RNEMD = 24, LIGHT = 25, VELOCITYFIELD = 26, MINIMIZER = 27, 
    FIXED = 28, HARMONIC = 29, CUBIC = 30, QUARTIC = 31, POLYNOMIAL = 32, 
    MORSE = 33, GHOSTBEND = 34, UREYBRADLEY = 35, COSINE = 36, GHOSTTORSION = 37, 
    CHARMM = 38, OPLS = 39, TRAPPE = 40, AMBERIMPROPER = 41, CHARMMIMPROPER = 42, 
    IMPROPERCOSINE = 43, CENTRALATOMHEIGHT = 44, DREIDING = 45, CHARGE = 46, 
    NODES = 47, ASSIGNEQUAL = 48, COLON = 49, COMMA = 50, QUESTIONMARK = 51, 
    SEMICOLON = 52, DOT = 53, LPAREN = 54, RPAREN = 55, LBRACKET = 56, RBRACKET = 57, 
    LCURLY = 58, RCURLY = 59, NUM_LONG = 60, NUM_INT = 61, NUM_FLOAT = 62, 
    NUM_DOUBLE = 63, CharLiteral = 64, StringLiteral = 65, ID = 66, Whitespace = 67, 
    Newline = 68, LineContinuation = 69, Comment = 70, CPPComment = 71, 
    PREPROC_DIRECTIVE = 72
  };

  explicit OMDLexer(antlr4::CharStream *input);

  ~OMDLexer() override;


      int deferredLineCount = 0;
      FilenameObserver* observer;

      void setObserver(FilenameObserver* osv) {
          observer = osv;
      }

      void initDeferredLineCount() {
          deferredLineCount = 0;
      }

      void deferredNewline() {
          deferredLineCount++;
      }


  std::string getGrammarFileName() const override;

  const std::vector<std::string>& getRuleNames() const override;

  const std::vector<std::string>& getChannelNames() const override;

  const std::vector<std::string>& getModeNames() const override;

  const antlr4::dfa::Vocabulary& getVocabulary() const override;

  antlr4::atn::SerializedATNView getSerializedATN() const override;

  const antlr4::atn::ATN& getATN() const override;

  // By default the static state used to implement the lexer is lazily initialized during the first
  // call to the constructor. You can call this function if you wish to initialize the static state
  // ahead of time.
  static void initialize();

private:

  // Individual action functions triggered by action() above.

  // Individual semantic predicate functions triggered by sempred() above.

};

