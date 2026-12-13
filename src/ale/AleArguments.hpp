#pragma once

#include <IO/ArgumentsHelper.hpp>

/**
 *  Parses and stores the program arguments
 */
class AleArguments {
public:
  /**
   *  Parse the arguments from main()
   */
  AleArguments(int iargc, char **iargv);

  /**
   *  Print AleRax help message
   */
  void printHelp() const;

  /**
   *  Return the command line used to call the AleRax executable
   */
  std::string getCommand() const;

  /**
   *  Print the command line used to call the AleRax executable
   */
  void printCommand() const;

  /**
   *  Print a user-friendly summary of the most important
   *  parameters set by the user
   */
  void printSummary() const;

  /**
   *  Print warnings if some of the arguments used are valid, but
   *  still might result in undesired behaviour
   */
  void printWarning() const;

  /**
   *  Check that the arguments are compatible with each other.
   *  If not, terminate the program with an explicit error message
   */
  void checkValid() const;

public:
  // parameters of the main() function
  int argc;
  char **argv;

  // input data
  std::string families;
  std::string speciesTree;

  // model
  std::string reconciliationModelStr;
  TransferConstaint transferConstraint;
  bool noDup;
  bool noDL;
  bool noTL;
  bool pruneSpeciesTree;
  std::string fractionMissingFile;
  CCPRooting ccpRooting;
  OriginationStrategy originationStrategy;
  unsigned int fixedPointIterations;
  bool memorySavings;
  double d;
  double l;
  double t;

  // search
  SpeciesTreeAlgorithm speciesTreeAlgorithm;
  SpeciesSearchStrategy speciesSearchStrategy;
  std::string speciesConstraintFile;
  bool inferSpeciationOrders;
  ModelParametrization modelParametrization;
  std::string optimizationClassFile;
  unsigned int gammaCategories;
  RecOpt recOpt;
  bool fixRates;
  bool skipThoroughRates;

  // highways
  bool highways;
  std::string highwayCandidateFile;
  unsigned int highwayCandidatesStep1;
  unsigned int highwayCandidatesStep2;

  // trimming
  unsigned int minCoveredSpecies;
  double trimFamilyRatio;
  double maxCladeSplitRatio;
  unsigned int sampleFrequency;

  // output
  std::string output;
  unsigned int geneTreeSamples;
  bool cleanupCCP;

  // random seed
  int seed;

  // experimental
  bool randomSpeciesRoot;
  bool randomSpeciesTopo;
  bool optVerbose;
};
