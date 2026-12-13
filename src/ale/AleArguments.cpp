#include "AleArguments.hpp"

#include <cstdlib>

#include <IO/Logger.hpp>
#include <parallelization/ParallelContext.hpp>

const unsigned int DEFAULT_HIGHWAY_CANDIDATES_1 = 100;
const unsigned int DEFAULT_HIGHWAY_CANDIDATES_2 = 50;
const unsigned int DEFAULT_SAMPLE_FREQUENCY = 1;
const unsigned int DEFAULT_MIN_COVERED_SPECIES = 4;
const double DEFAULT_TRIM_FAMILY_RATIO = 0.0;
const double DEFAULT_MAX_SPLIT_RATIO = -1.0;
const double DEFAULT_DTL_RATES = 0.1;

AleArguments::AleArguments(int iargc, char **iargv)
    : argc(iargc), argv(iargv), reconciliationModelStr("UndatedDTL"),
      transferConstraint(TransferConstaint::PARENTS), noDup(false), noDL(false),
      noTL(false), pruneSpeciesTree(false), ccpRooting(CCPRooting::UNIFORM),
      originationStrategy(OriginationStrategy::UNIFORM),
      fixedPointIterations(4), memorySavings(false), d(DEFAULT_DTL_RATES),
      l(DEFAULT_DTL_RATES), t(DEFAULT_DTL_RATES),
      speciesTreeAlgorithm(SpeciesTreeAlgorithm::User),
      speciesSearchStrategy(SpeciesSearchStrategy::SKIP),
      inferSpeciationOrders(false),
      modelParametrization(ModelParametrization::GLOBAL), gammaCategories(1),
      recOpt(RecOpt::LBFGSB), fixRates(false), skipThoroughRates(false),
      highways(false), highwayCandidatesStep1(DEFAULT_HIGHWAY_CANDIDATES_1),
      highwayCandidatesStep2(DEFAULT_HIGHWAY_CANDIDATES_2),
      minCoveredSpecies(DEFAULT_MIN_COVERED_SPECIES),
      trimFamilyRatio(DEFAULT_TRIM_FAMILY_RATIO),
      maxCladeSplitRatio(DEFAULT_MAX_SPLIT_RATIO),
      sampleFrequency(DEFAULT_SAMPLE_FREQUENCY), output("alerax_output"),
      geneTreeSamples(100), cleanupCCP(false), seed(123),
      randomSpeciesRoot(false), randomSpeciesTopo(false), optVerbose(false) {
  if (argc == 1) {
    printHelp();
    ParallelContext::abort(0);
  }
  auto printDeprecated = [](const std::string &oldArg,
                            const std::string &newArg) {
    Logger::info << "Warning: " << oldArg << " is deprecated and "
                 << "has been replaced with " << newArg << std::endl;
  };
  for (int i = 1; i < argc; ++i) {
    std::string arg(argv[i]);
    if (arg == "-h" || arg == "--help") {
      printHelp();
      ParallelContext::abort(0);
    } else if (arg == "-p" || arg == "--prefix") {
      output = std::string(argv[++i]);
    } else if (arg == "-f" || arg == "--families") {
      families = std::string(argv[++i]);
    } else if (arg == "-s" || arg == "--species-tree") {
      speciesTree = std::string(argv[++i]);
      speciesTreeAlgorithm = Enums::strToSpeciesTree(speciesTree);
    } else if (arg == "--species-tree-search") {
      speciesSearchStrategy =
          ArgumentsHelper::strToSpeciesSearchStrategy(std::string(argv[++i]));
    } else if (arg == "--species-tree-constraints") {
      speciesConstraintFile = std::string(argv[++i]);
    } else if (arg == "--infer-speciation-order") {
      inferSpeciationOrders = true;
    } else if (arg == "-g" || arg == "--gene-tree-samples") {
      geneTreeSamples = atoi(argv[++i]);
    } else if (arg == "-r" || arg == "--rec-model") {
      reconciliationModelStr = std::string(argv[++i]);
    } else if (arg == "--transfer-constraint") {
      transferConstraint =
          ArgumentsHelper::strToTransferConstraint(std::string(argv[++i]));
    } else if (arg == "--no-dup") {
      noDup = noDL = true;
    } else if (arg == "--no-dl") {
      noDL = true;
    } else if (arg == "--no-tl") {
      noTL = true;
    } else if (arg == "--fixed-point-iterations") {
      fixedPointIterations = atoi(argv[++i]);
    } else if (arg == "--memory-savings") {
      memorySavings = true;
    } else if (arg == "--d") {
      d = atof(argv[++i]);
    } else if (arg == "--l") {
      l = atof(argv[++i]);
    } else if (arg == "--t") {
      t = atof(argv[++i]);
    } else if (arg == "--model-parametrization") {
      std::string temp(argv[++i]);
      modelParametrization = Enums::strToModelParametrization(temp);
      if (modelParametrization == ModelParametrization::CUSTOM) {
        optimizationClassFile = temp;
      }
    } else if (arg == "--speciation-gamma-categories") {
      gammaCategories = atoi(argv[++i]);
    } else if (arg == "--rate-optimizer") {
      recOpt = ArgumentsHelper::strToRecOpt(std::string(argv[++i]));
    } else if (arg == "--fix-rates") {
      fixRates = true;
    } else if (arg == "--skip-thorough-rates") {
      skipThoroughRates = true;
    } else if (arg == "--prune-species-tree") {
      pruneSpeciesTree = true;
    } else if (arg == "--fraction-missing-file") {
      fractionMissingFile = std::string(argv[++i]);
    } else if (arg == "--gene-tree-rooting") {
      ccpRooting = ArgumentsHelper::strToCCPRooting(std::string(argv[++i]));
    } else if (arg == "--origination") {
      originationStrategy = Enums::strToOrigination(std::string(argv[++i]));
    } else if (arg == "--highways") {
      highways = true;
    } else if (arg == "--highway-candidates-file") {
      highwayCandidateFile = std::string(argv[++i]);
    } else if (arg == "--highway-candidates-step1") {
      highwayCandidatesStep1 = atoi(argv[++i]);
    } else if (arg == "--highway-candidates-step2") {
      highwayCandidatesStep2 = atoi(argv[++i]);
    } else if (arg == "--min-covered-species") {
      minCoveredSpecies = atof(argv[++i]);
    } else if (arg == "--trim-ratio") {
      trimFamilyRatio = atof(argv[++i]);
    } else if (arg == "--max-clade-split-ratio") {
      maxCladeSplitRatio = atof(argv[++i]);
    } else if (arg == "--ccp-sample-frequency") {
      sampleFrequency = atoi(argv[++i]);
    } else if (arg == "--cleanup-ccp") {
      cleanupCCP = true;
    } else if (arg == "--seed") {
      seed = atoi(argv[++i]);
    } else if (arg == "--randomize-species-root") {
      randomSpeciesRoot = true;
    } else if (arg == "--randomize-species-topology") {
      randomSpeciesTopo = true;
    } else if (arg == "--verbose-opt") {
      optVerbose = true;
      /* start recently renamed options */
    } else if (arg == "--per-family-rates") {
      printDeprecated(arg, "--model-parametrization PER-FAMILY");
      modelParametrization = ModelParametrization::PER_FAMILY;
    } else if (arg == "--per-species-rates") {
      printDeprecated(arg, "--model-parametrization PER-SPECIES");
      modelParametrization = ModelParametrization::PER_SPECIES;
    } else if (arg == "--speciation-probability-categories") {
      printDeprecated(arg, "--speciation-gamma-categories");
      gammaCategories = atoi(argv[++i]);
    } else if (arg == "--rec-opt") {
      printDeprecated(arg, "--rate-optimizer");
      recOpt = ArgumentsHelper::strToRecOpt(std::string(argv[++i]));
    } else if (arg == "--highway-candidate-file") {
      printDeprecated(arg, "--highway-candidates-file");
      highwayCandidateFile = std::string(argv[++i]);
    } else if (arg == "--highway-candidate-step1") {
      printDeprecated(arg, "--highway-candidates-step1");
      highwayCandidatesStep1 = atoi(argv[++i]);
    } else if (arg == "--highway-candidate-step2") {
      printDeprecated(arg, "--highway-candidates-step2");
      highwayCandidatesStep2 = atoi(argv[++i]);
    } else if (arg == "--skip-ratio") {
      printDeprecated(arg, "--trim-ratio");
      trimFamilyRatio = atof(argv[++i]);
    } else if (arg == "--gene-tree-sample-frequency") {
      printDeprecated(arg, "--ccp-sample-frequency");
      sampleFrequency = atoi(argv[++i]);
    } else if (arg == "--verbose-opt-rates") {
      printDeprecated(arg, "--verbose-opt");
      optVerbose = true;
      /* end recently renamed options */
    } else {
      Logger::info << "\nUnknown argument " << arg << "\n" << std::endl;
      ParallelContext::abort(0);
    }
  }
}

std::string AleArguments::getCommand() const {
  auto cmd = std::string(argv[0]);
  for (int i = 1; i < argc; ++i) {
    cmd += " " + std::string(argv[i]);
  }
  return cmd;
}

void AleArguments::printCommand() const {
  Logger::timed << "AleRax was called as follows:" << std::endl;
  Logger::info << getCommand() << std::endl << std::endl;
}

static std::string getOnOff(bool isOn) { return (isOn) ? "ON" : "OFF"; }

void AleArguments::printSummary() const {
  Logger::timed << "Run settings:" << std::endl;
  Logger::info << "\tOutput directory: " << output << std::endl;
  Logger::info << "\tFamilies information: " << families << std::endl;
  Logger::info << "\tStarting species tree: ";
  switch (speciesTreeAlgorithm) {
  case SpeciesTreeAlgorithm::User:
    Logger::info << "will be imported from the user file: " << speciesTree
                 << std::endl;
    break;
  case SpeciesTreeAlgorithm::Random:
    Logger::info << "will be generated randomly" << std::endl;
    break;
  default:
    Logger::info << "will be generated with the method " << speciesTree
                 << std::endl;
    break;
  }
#ifdef WITH_MPI
  Logger::info << "\tMPI ranks: " << ParallelContext::getSize() << std::endl;
#else
  Logger::info << "\tYou are running AleRax without MPI (no parallelization)"
               << std::endl;
#endif
  Logger::info << "\tRandom seed: " << seed << std::endl;
  Logger::info << "\tReconciliation model: " << reconciliationModelStr
               << std::endl;
  Logger::info << "\tTransfer constraint: ";
  switch (transferConstraint) {
  case TransferConstaint::NONE:
    Logger::info << "no constraint" << std::endl;
    break;
  case TransferConstaint::PARENTS:
    Logger::info << "transfers to parents are forbidden" << std::endl;
    break;
  case TransferConstaint::RELDATED:
    Logger::info << "transfers to the past are forbidden" << std::endl;
    break;
  }
  if (noDup) {
    Logger::info << "\tThe model will not consider D events" << std::endl;
  }
  if (noDL) {
    Logger::info << "\tThe model will not consider DL events" << std::endl;
  }
  if (noTL) {
    Logger::info << "\tThe model will not consider TL events" << std::endl;
  }
  Logger::info << "\tFixed-point iterations: " << fixedPointIterations
               << std::endl;
  Logger::info << "\tMemory savings: " << getOnOff(memorySavings) << std::endl;
  Logger::info << "\tModel parametrization: ";
  switch (modelParametrization) {
  case ModelParametrization::GLOBAL:
    Logger::info << "rates are global to all species and families" << std::endl;
    break;
  case ModelParametrization::PER_FAMILY:
    Logger::info << "each family has a different set of rates "
                 << "common to all species" << std::endl;
    break;
  case ModelParametrization::PER_SPECIES:
    Logger::info << "each species has a different set of rates "
                 << "common to all families" << std::endl;
    break;
  case ModelParametrization::ORIGINATION_PER_SPECIES:
    Logger::info << "each species has a different origination rate, "
                 << "other rates are global" << std::endl;
    break;
  case ModelParametrization::CUSTOM:
    Logger::info << "is described in the user file: " << optimizationClassFile
                 << std::endl;
    break;
  }
  if (gammaCategories > 1) {
    Logger::info << "\tSpeciation probability categories: " << gammaCategories
                 << std::endl;
  }
  Logger::info << "\tRate optimizer: " << ArgumentsHelper::recOptToStr(recOpt)
               << std::endl;
  if (fixRates) {
    Logger::info << "\tStarting model rates (d,l,t) = (" << d << "," << l << ","
                 << t << ") will not be optimized" << std::endl;
  }
  if (skipThoroughRates) {
    Logger::info << "\tThorough final model rate optimization will be skipped"
                 << std::endl;
  }
  Logger::info << "\tPrune species mode: " << getOnOff(pruneSpeciesTree)
               << std::endl;
  if (fractionMissingFile.size()) {
    Logger::info << "\tFraction of missing gene file: " << fractionMissingFile
                 << std::endl;
  }
  Logger::info << "\tGene tree rooting: ";
  switch (ccpRooting) {
  case CCPRooting::UNIFORM:
    Logger::info << "all gene tree root positions are considered with the "
                 << "same probability" << std::endl;
    break;
  case CCPRooting::ROOTED:
    Logger::info << "only the roots of the input gene trees are considered"
                 << std::endl;
    break;
  case CCPRooting::MAD:
    Logger::info << "all gene tree root positions are considered, weighted "
                 << "by their MAD scores" << std::endl;
    break;
  }
  Logger::info << "\tOrigination strategy: ";
  switch (originationStrategy) {
  case OriginationStrategy::UNIFORM:
    Logger::info << "gene families can originate from each species with the "
                 << "same probability" << std::endl;
    break;
  case OriginationStrategy::ROOT:
    Logger::info << "gene families only originate at the root of the "
                 << "species tree" << std::endl;
    break;
  case OriginationStrategy::LCA:
    Logger::info << "gene families only originate at the LCA of the species "
                 << "that they cover" << std::endl;
    break;
  case OriginationStrategy::OPTIMIZE:
    Logger::info << "gene families originate according to estimated "
                 << "per-species probabilities" << std::endl;
    break;
  }
  Logger::info << "\tSpecies tree search: ";
  switch (speciesSearchStrategy) {
  case SpeciesSearchStrategy::SKIP:
  case SpeciesSearchStrategy::EVAL:
    Logger::info << "skip species tree search" << std::endl;
    break;
  case SpeciesSearchStrategy::REROOT:
    Logger::info << "reroot the starting species tree based on the "
                 << "gene tree distributions" << std::endl;
    break;
  case SpeciesSearchStrategy::HYBRID:
  case SpeciesSearchStrategy::SPR:
  case SpeciesSearchStrategy::TRANSFERS:
    Logger::info << "infer the optimal species tree topology from the "
                 << "gene tree distributions" << std::endl;
    break;
  }
  if (speciesConstraintFile.size()) {
    Logger::info << "\tSpecies tree constraint file: " << speciesConstraintFile
                 << std::endl;
  }
  if (randomSpeciesTopo) {
    Logger::info << "\tAleRax will randomize the starting species tree topology"
                 << std::endl;
  } else if (randomSpeciesRoot) {
    Logger::info << "\tAleRax will randomize the starting species tree rooting"
                 << std::endl;
  }
  if (inferSpeciationOrders) {
    Logger::info << "\tAleRax will estimate the relative order of speciation "
                 << "events from the inferred HGTs" << std::endl;
  }
  if (highways) {
    Logger::info << "\tAleRax will infer highways of horizontal gene transfer"
                 << std::endl;
    if (highwayCandidateFile.size()) {
      Logger::info << "\tCandidate highways will be obtained from the "
                   << "user file: " << highwayCandidateFile << std::endl;
    } else {
      Logger::info << "\tCandidate highways will be obtained from "
                   << "reconciliations, max candidates: "
                   << highwayCandidatesStep1 << std::endl;
    }
    Logger::info << "\tMax number of the best highways to retain after "
                 << "filtering the candidates: " << highwayCandidatesStep2
                 << std::endl;
  }
  Logger::info << "\tNumber of reconciled gene trees to sample: "
               << geneTreeSamples << std::endl;
  Logger::info << "\tAleRax will exclude gene families covering less than "
               << minCoveredSpecies << " species" << std::endl;
  if (trimFamilyRatio != DEFAULT_TRIM_FAMILY_RATIO) {
    Logger::info << "\tAleRax will exclude top " << trimFamilyRatio * 100
                 << "\% of the gene families with the highest numbers of "
                 << "observed clades" << std::endl;
  }
  if (maxCladeSplitRatio != DEFAULT_MAX_SPLIT_RATIO) {
    Logger::info << "\tAleRax will exclude gene families with the "
                 << "observed clades to gene nodes ratio greater than "
                 << maxCladeSplitRatio << std::endl;
  }
  if (sampleFrequency != DEFAULT_SAMPLE_FREQUENCY) {
    Logger::info << "\tAleRax will use only every i-th tree from the given "
                 << "gene tree distributions to obtain observed clades, "
                 << "i = " << sampleFrequency << std::endl;
  }
  printWarning();
  Logger::info << std::endl;
}

void AleArguments::printHelp() const {
  Logger::info << "Printing help message:" << std::endl;
  Logger::info << "General options:" << std::endl;
  Logger::info << "\t-h, --help" << std::endl;
  Logger::info << "\t-f, --families <FAMILIES FILE>" << std::endl;
  Logger::info << "\t-s, --species-tree <SPECIES TREE> "
               << "{Random, MiniNJ, <filepath>}" << std::endl;
  Logger::info << "\t-p, --prefix <OUTPUT DIR>" << std::endl;
  Logger::info << "\t-g, --gene-tree-samples <number of samples>" << std::endl;
  Logger::info << "\t--seed <seed>" << std::endl;
  Logger::info << "\t--cleanup-ccp" << std::endl;

  Logger::info << "Reconciliation model options:" << std::endl;
  Logger::info << "\t-r, --rec-model <reconciliation model> "
               << "{UndatedDL, UndatedDTL}" << std::endl;
  Logger::info << "\t--transfer-constraint {NONE, PARENTS, RELDATED}"
               << std::endl;
  Logger::info << "\t--model-parametrization {GLOBAL, PER-FAMILY, PER-SPECIES, "
               << "ORIGINATION-PER-SPECIES, <filepath>}" << std::endl;
  Logger::info << "\t--speciation-gamma-categories <number of categories>"
               << std::endl;
  Logger::info << "\t--rate-optimizer {LBFGSB, GRADIENT, SIMPLEX, GSL_SIMPLEX}"
               << std::endl;
  Logger::info << "\t--d/l/t <value>" << std::endl;
  Logger::info << "\t--fix-rates" << std::endl;
  Logger::info << "\t--skip-thorough-rates" << std::endl;
  Logger::info << "\t--verbose-opt" << std::endl;
  Logger::info << "\t--gene-tree-rooting {UNIFORM, MAD, ROOTED}" << std::endl;
  Logger::info << "\t--origination {UNIFORM, ROOT, LCA, OPTIMIZE}" << std::endl;
  Logger::info << "\t--prune-species-tree" << std::endl;
  Logger::info << "\t--fraction-missing-file <filepath>" << std::endl;
  Logger::info << "\t--no-dup" << std::endl;
  Logger::info << "\t--no-dl" << std::endl;
  Logger::info << "\t--no-tl" << std::endl;
  Logger::info << "\t--fixed-point-iterations <int>" << std::endl;
  Logger::info << "\t--memory-savings" << std::endl;

  Logger::info << "Search strategy options:" << std::endl;
  Logger::info << "\t--species-tree-search {HYBRID, REROOT, SKIP}" << std::endl;
  Logger::info << "\t--species-tree-constraints <filepath>" << std::endl;
  Logger::info << "\t--infer-speciation-order" << std::endl;
  Logger::info << "\t--randomize-species-root" << std::endl;
  Logger::info << "\t--randomize-species-topology" << std::endl;

  Logger::info << "Trimming options:" << std::endl;
  Logger::info << "\t--min-covered-species <int>" << std::endl;
  Logger::info << "\t--trim-ratio <proportion>" << std::endl;
  Logger::info << "\t--max-clade-split-ratio <value>" << std::endl;
  Logger::info << "\t--ccp-sample-frequency <int>" << std::endl;

  Logger::info << "Transfer highway options:" << std::endl;
  Logger::info << "\t--highways" << std::endl;
  Logger::info << "\t--highway-candidates-file <filepath>" << std::endl;
  Logger::info << "\t--highway-candidates-step1 <int>" << std::endl;
  Logger::info << "\t--highway-candidates-step2 <int>" << std::endl;

  Logger::info << "For a more detailed description please check the wiki on "
               << "our github page:" << std::endl;
  Logger::info << "https://github.com/BenoitMorel/AleRax/wiki" << std::endl;
  Logger::info << std::endl;
}

void AleArguments::printWarning() const {
  if (speciesSearchStrategy != SpeciesSearchStrategy::SKIP &&
      (modelParametrization == ModelParametrization::PER_SPECIES ||
       modelParametrization == ModelParametrization::ORIGINATION_PER_SPECIES)) {
    Logger::info << "\nWARNING: per-species rates are not continually updated "
                 << "during species tree search. Use with caution!\n"
                 << std::endl;
  }
  if (transferConstraint == TransferConstaint::NONE) {
    Logger::info << "\nWARNING: --transfer-constraint NONE is biologically "
                 << "nonsensical. Use for testing purposes only!\n"
                 << std::endl;
  }
}

void AleArguments::checkValid() const {
  bool ok = true;
  // unspecified args
  if (families.empty()) {
    ok = false;
    Logger::info << "\nError: please specify the families file "
                 << "with --families <FAMILIES FILE>" << std::endl;
  }
  if (speciesTree.empty()) {
    ok = false;
    Logger::info << "\nError: please specify the species tree file or algo "
                 << "with --species-tree <SPECIES TREE>" << std::endl;
  }
  // species tree block
  if (speciesSearchStrategy == SpeciesSearchStrategy::HYBRID &&
      transferConstraint == TransferConstaint::RELDATED) {
    ok = false;
    Logger::info << "\nError: species tree search is not compatible "
                 << "with --transfer-constraint RELDATED" << std::endl;
  }
  if (speciesSearchStrategy == SpeciesSearchStrategy::REROOT &&
      transferConstraint == TransferConstaint::RELDATED &&
      !inferSpeciationOrders) {
    ok = false;
    Logger::info << "\nError: species tree root inference is not compatible "
                 << "with --transfer-constraint RELDATED unless "
                 << "using --infer-speciation-order" << std::endl;
  }
  if (speciesConstraintFile.size() &&
      speciesTreeAlgorithm != SpeciesTreeAlgorithm::User) {
    ok = false;
    Logger::info << "\nError: constrained species tree search requires "
                 << "a user-provided starting species tree" << std::endl;
  }
  if ((randomSpeciesRoot || randomSpeciesTopo) &&
      transferConstraint == TransferConstaint::RELDATED) {
    ok = false;
    Logger::info << "\nError: species tree randomization is not compatible "
                 << "with --transfer-constraint RELDATED" << std::endl;
  }
  // recmodel block
  if (reconciliationModelStr != "UndatedDTL") {
    if (transferConstraint != TransferConstaint::PARENTS) {
      ok = false;
      Logger::info << "\nError: --transfer-constraint can only be used "
                   << "with --rec-model UndatedDTL" << std::endl;
    }
    if (noDup) {
      ok = false;
      Logger::info << "\nError: --no-dup can only be used "
                   << "with --rec-model UndatedDTL" << std::endl;
    }
    if (noTL) {
      ok = false;
      Logger::info << "\nError: --no-tl can only be used "
                   << "with --rec-model UndatedDTL" << std::endl;
    }
    if (highways) {
      ok = false;
      Logger::info << "\nError: --highways can only be used "
                   << "with --rec-model UndatedDTL" << std::endl;
    }
  }
  if (noDup && noTL) {
    ok = false;
    Logger::info << "\nError: --no-dup cannot be used "
                 << "with --no-tl" << std::endl;
  }
  if (fixedPointIterations < 1) {
    ok = false;
    Logger::info << "\nError: --fixed-point-iterations can only take "
                 << "values >= 1" << std::endl;
  }
  if (d <= 0.0 || l <= 0.0 || t <= 0.0) {
    ok = false;
    Logger::info << "\nError: --d and --l and --t can only take "
                 << "values > 0.0" << std::endl;
  }
  // missing species block
  if (pruneSpeciesTree && fractionMissingFile.size()) {
    ok = false;
    Logger::info << "\nError: --fraction-missing-file cannot be used "
                 << "with --prune-species-tree" << std::endl;
  }
  // model parametrization block
  if ((modelParametrization == ModelParametrization::GLOBAL ||
       modelParametrization == ModelParametrization::PER_FAMILY) &&
      originationStrategy == OriginationStrategy::OPTIMIZE) {
    ok = false;
    Logger::info << "\nError: --origination OPTIMIZE cannot be used "
                 << "with --model-parametrization GLOBAL or "
                 << "--model-parametrization PER-FAMILY" << std::endl;
  }
  if (modelParametrization == ModelParametrization::ORIGINATION_PER_SPECIES &&
      originationStrategy != OriginationStrategy::OPTIMIZE) {
    ok = false;
    Logger::info << "\nError: --model-parametrization ORIGINATION-PER-SPECIES "
                 << "can only be used with --origination OPTIMIZE" << std::endl;
  }
  if (modelParametrization == ModelParametrization::PER_FAMILY &&
      gammaCategories > 1) {
    ok = false;
    Logger::info << "\nError: --speciation-gamma-categories cannot be used "
                 << "with --model-parametrization PER-FAMILY" << std::endl;
  }
  if (gammaCategories < 1) {
    ok = false;
    Logger::info << "\nError: --speciation-gamma-categories can only take "
                 << "values >= 1" << std::endl;
  }
  // reldating block
  if (transferConstraint != TransferConstaint::RELDATED &&
      inferSpeciationOrders) {
    ok = false;
    Logger::info << "\nError: --infer-speciation-order can only be used "
                 << "with --transfer-constraint RELDATED" << std::endl;
  }
  // highway block
  if (!highways) {
    if (highwayCandidateFile.size()) {
      ok = false;
      Logger::info << "\nError: --highway-candidates-file can only be used "
                   << "with --highways" << std::endl;
    }
    if (highwayCandidatesStep1 != DEFAULT_HIGHWAY_CANDIDATES_1) {
      ok = false;
      Logger::info << "\nError: --highway-candidate-step1 can only be used "
                   << "with --highways" << std::endl;
    }
    if (highwayCandidatesStep2 != DEFAULT_HIGHWAY_CANDIDATES_2) {
      ok = false;
      Logger::info << "\nError: --highway-candidate-step2 can only be used "
                   << "with --highways" << std::endl;
    }
  }
  if (highwayCandidateFile.size() &&
      highwayCandidatesStep1 != DEFAULT_HIGHWAY_CANDIDATES_1) {
    ok = false;
    Logger::info << "\nError: --highway-candidate-step1 cannot be used "
                 << "with --highway-candidates-file" << std::endl;
  }
  // trimming block
  if (minCoveredSpecies < 1) {
    ok = false;
    Logger::info << "\nError: --min-covered-species can only take "
                 << "values >= 1" << std::endl;
  }
  if (trimFamilyRatio < 0.0 || trimFamilyRatio > 1.0) {
    ok = false;
    Logger::info << "\nError: --trim-ratio can only take "
                 << "values from interval [0.0,1.0]" << std::endl;
  }
  if (maxCladeSplitRatio < 0.0 && maxCladeSplitRatio != -1.0) {
    ok = false;
    Logger::info << "\nError: --max-clade-split-ratio can only take "
                 << "values >= 0.0 or -1.0" << std::endl;
  }
  if (sampleFrequency < 1) {
    ok = false;
    Logger::info << "\nError: --ccp-sample-frequency can only take "
                 << "values >= 1" << std::endl;
  }
  // final
  if (!ok) {
    Logger::info << std::endl;
    ParallelContext::abort(0);
  }
}
