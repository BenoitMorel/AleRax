#include "AleOptimizer.hpp"

#include <algorithm>
#include <cassert>

#include <IO/FileSystem.hpp>
#include <IO/Logger.hpp>
#include <IO/ParallelOfstream.hpp>
#include <maths/Random.hpp>
#include <parallelization/ParallelContext.hpp>
#include <search/DatedSpeciesTreeSearch.hpp>
#include <search/SpeciesRootSearch.hpp>
#include <search/SpeciesSPRSearch.hpp>
#include <search/SpeciesTransferSearch.hpp>
#include <util/Paths.hpp>
#include <util/Scenario.hpp>

AleOptimizer::AleOptimizer(const std::string &speciesTreeFile,
                           const std::string &speciesConstraintFile,
                           const Families &families, const RecModelInfo &info,
                           const ModelParametrization &modelParametrization,
                           const std::string &optimizationClassFile,
                           const Parameters &startingRates, bool optimizeRates,
                           bool optimizeVerbose, const std::string &outputDir)
    : _families(families),               // global families
      _geneTrees(families, false, true), // init local families
      _info(info), _rootLikelihoods(getLocalFamilyNumber()),
      _outputDir(outputDir), _enableCheckpoints(true) {
  // init the current state (from checkpoint or de novo)
  _state.speciesTree = std::make_unique<SpeciesTree>(
      speciesTreeFile, true, getRecModelInfo().isDated());
  getSpeciesTree().initFixedClades(speciesConstraintFile);
  if (checkpointExists()) {
    Logger::info << "Loading checkpoint information..." << std::endl;
    for (unsigned int i = 0; i < getLocalFamilyNumber(); ++i) {
      _state.localFamilyNames.push_back(_geneTrees.getTrees()[i].name);
    }
    _state.unserialize(getCheckpointDir(_outputDir));
  } else {
    for (unsigned int i = 0; i < getLocalFamilyNumber(); ++i) {
      _state.localFamilyNames.push_back(_geneTrees.getTrees()[i].name);
      _state.perLocalFamilyModelParams.push_back(AleModelParameters(
          startingRates, getSpeciesTree().getTree().getNodeNumber()));
    }
  }
  // init the species tree interface
  _speciesTreeSearchState = std::make_unique<SpeciesSearchState>(
      getSpeciesTree(), speciesTreeFile, getLocalFamilyNumber());
  _speciesTreeSearchState->addListener(this);
  getSpeciesTree().addListener(this);
  ParallelContext::barrier();
  // init the evaluator
  _evaluator = std::make_unique<AleEvaluator>(
      *this, getSpeciesTree(), getRecModelInfo(), modelParametrization,
      optimizationClassFile, getMixtureAlpha(), getTransferHighways(),
      getModelParameters(), optimizeRates, optimizeVerbose, _families,
      _geneTrees);
  Logger::timed << "Initial ll=" << getEvaluator().computeLikelihood()
                << std::endl;
}

void AleOptimizer::randomizeRoot() {
  assert(getCurrentStep() == AleStep::Init);
  auto &speciesTree = getSpeciesTree();
  auto N = speciesTree.getTree().getNodeNumber();
  for (unsigned int i = 0; i < N * N; ++i) {
    auto direction = Random::getUInt() % 4;
    if (SpeciesTreeOperator::canChangeRoot(speciesTree, direction)) {
      SpeciesTreeOperator::changeRoot(speciesTree, direction);
    }
  }
  Logger::timed << "Random root ll=" << getEvaluator().computeLikelihood()
                << std::endl;
}

void AleOptimizer::randomizeTopology() {
  assert(getCurrentStep() == AleStep::Init);
  auto &speciesTree = getSpeciesTree();
  auto N = speciesTree.getTree().getNodeNumber();
  for (unsigned int i = 0; i < N * N; ++i) {
    auto prune = Random::getUInt(0, N - 1);
    auto regraft = Random::getUInt(0, N - 1);
    if (SpeciesTreeOperator::canApplySPRMove(speciesTree, prune, regraft)) {
      SpeciesTreeOperator::applySPRMove(speciesTree, prune, regraft);
    }
  }
  Logger::timed << "Random topology ll=" << getEvaluator().computeLikelihood()
                << std::endl;
}

void AleOptimizer::optimize() {
  assert(getCurrentStep() == AleStep::SpeciesTreeOpt);
  PerFamLL initialPerFamLL;
  auto ll = getEvaluator().computeLikelihood(&initialPerFamLL);
  _speciesTreeSearchState->bestLL = ll;
  _speciesTreeSearchState->farFromPlausible = true;
  _speciesTreeSearchState->betterTreeCallback(ll, initialPerFamLL);
  // Initial root search
  Logger::info << std::endl;
  rootSearch(3);
  // Alternate transfer search and normal SPR search,
  // until one cannot find a better tree.
  // Run each at least once
  size_t hash1 = getSpeciesTree().getHash();
  size_t hash2 = 0;
  unsigned int index = 0;
  do {
    if (index++ % 2 == 0) {
      Logger::info << std::endl;
      transferSearch();
    } else {
      Logger::info << std::endl;
      sprSearch(1);
    }
    if (!_speciesTreeSearchState->farFromPlausible) {
      Logger::info << std::endl;
      rootSearch(3);
    }
    hash2 = getSpeciesTree().getHash();
    std::swap(hash1, hash2);
  } while (hash1 != hash2);
  // Final root search
  Logger::info << std::endl;
  rootSearch(-1);
}

void AleOptimizer::reroot() {
  assert(getCurrentStep() == AleStep::SpeciesTreeOpt);
  PerFamLL initialPerFamLL;
  auto ll = getEvaluator().computeLikelihood(&initialPerFamLL);
  _speciesTreeSearchState->bestLL = ll;
  _speciesTreeSearchState->farFromPlausible = true;
  _speciesTreeSearchState->betterTreeCallback(ll, initialPerFamLL);
  // Optimize rates and run a local root search.
  // If the species tree is dated, run the second
  // local root search with thorough date optimization
  Logger::info << std::endl;
  optimizeModelRates(true);
  if (_info.isDated()) {
    Logger::info << std::endl;
    Logger::timed << "First root search, non-thorough dating" << std::endl;
    rootSearch(5, false);
    Logger::info << std::endl;
    Logger::timed << "Second root search, thorough dating" << std::endl;
    rootSearch(2, true);
  } else {
    Logger::info << std::endl;
    rootSearch(5);
  }
}

double AleOptimizer::rootSearch(unsigned int maxDepth, bool thorough) {
  _rootLikelihoods.reset();
  if (thorough) {
    _speciesTreeSearchState->farFromPlausible = false;
  }
  SpeciesRootSearch::rootSearch(getSpeciesTree(), getEvaluator(),
                                *_speciesTreeSearchState, maxDepth,
                                &_rootLikelihoods);
  auto ll = _speciesTreeSearchState->bestLL;
  saveCheckpoint();
  saveSpeciesRootSupports();
  return ll;
}

double AleOptimizer::transferSearch() {
  SpeciesTransferSearch::transferSearch(getSpeciesTree(), getEvaluator(),
                                        *_speciesTreeSearchState);
  auto ll = _speciesTreeSearchState->bestLL;
  Logger::timed << "After normal search: LL=" << ll << std::endl;
  saveCheckpoint();
  return ll;
}

double AleOptimizer::sprSearch(unsigned int radius) {
  SpeciesSPRSearch::SPRSearch(getSpeciesTree(), getEvaluator(),
                              *_speciesTreeSearchState, radius);
  auto ll = _speciesTreeSearchState->bestLL;
  Logger::timed << "After normal search: LL=" << ll << std::endl;
  saveCheckpoint();
  saveSpeciesBranchSupports();
  return ll;
}

double AleOptimizer::optimizeModelRates(bool thorough) {
  getEvaluator().optimizeModelRates(thorough);
  PerFamLL perFamLL;
  auto ll = getEvaluator().computeLikelihood(&perFamLL);
  _speciesTreeSearchState->betterLikelihoodCallback(ll, perFamLL);
  saveCheckpoint();
  return ll;
}

void AleOptimizer::optimizeDates(bool thorough) {
  assert(getCurrentStep() == AleStep::RelDating);
  if (!_info.isDated()) {
    return;
  }
  auto initialLL = _speciesTreeSearchState->bestLL;
  unsigned int datingsNumber =
      500; // number of independent searches from random datings
  unsigned int backupsNumber =
      20; // max number of best datings to continue with
  Logger::timed << "[Species search] Inferring speciation order for "
                << datingsNumber << " random datings" << std::endl;
  auto scoredBackups = DatedSpeciesTreeSearch::getBestDatingsFromReconciliation(
      getSpeciesTree(), getEvaluator(), datingsNumber, backupsNumber);
  Logger::timed << "[Species search] Best " << backupsNumber
                << " dating likelihoods from random datings:" << std::endl;
  for (const auto &sb : scoredBackups) {
    Logger::info << sb.score << " ";
  }
  Logger::info << std::endl;
  auto bestLL = scoredBackups[0].score;
  auto llDiff = bestLL - initialLL;
  if (llDiff > 0.0) {
    Logger::timed << "[Species search] Accept improvement from random datings: "
                  << "bestLL=" << bestLL << ", llDiff=" << llDiff << std::endl;
    SpeciesTreeOperator::restoreDates(getSpeciesTree(),
                                      scoredBackups[0].backup);
  } else {
    Logger::timed << "[Species search] No improvement from random datings: "
                  << "bestLL=" << bestLL << ", llDiff=" << llDiff << std::endl;
  }
  DatedSpeciesTreeSearch::optimizeDates(getSpeciesTree(), getEvaluator(),
                                        *_speciesTreeSearchState, thorough);
  saveCheckpoint();
  saveSpeciesTree();
  Logger::timed << "Species tree with ordered speciations: "
                << _speciesTreeSearchState->pathToBestSpeciesTree << std::endl;
}

void AleOptimizer::onSpeciesDatesChange() {
  getEvaluator().onSpeciesDatesChange();
}

void AleOptimizer::onSpeciesTreeChange(
    const std::unordered_set<corax_rnode_t *> *nodesToInvalidate) {
  getEvaluator().onSpeciesTreeChange(nodesToInvalidate);
}

void AleOptimizer::betterTreeCallback() { saveCheckpoint(); }

void AleOptimizer::onBetterParametersFoundCallback() {
  if (_enableCheckpoints) {
    saveCheckpoint();
  }
}

void AleOptimizer::saveSpeciesTree() {
  auto out = _speciesTreeSearchState->pathToBestSpeciesTree;
  getSpeciesTree().saveToFile(out, true);
  // Logger::info << "save species tree to " << out << std::endl;
  ParallelContext::barrier();
}

void AleOptimizer::saveSpeciesBranchSupports() {
  auto outKH =
      Paths::getSpeciesTreeFile(_outputDir, "species_tree_support_kh.newick");
  _speciesTreeSearchState->saveSpeciesTreeKH(outKH);
  // Logger::info << "save KH branch support tree to " << outKH << std::endl;
  auto outBP =
      Paths::getSpeciesTreeFile(_outputDir, "species_tree_support_bp.newick");
  _speciesTreeSearchState->saveSpeciesTreeBP(outBP);
  // Logger::info << "save BP branch support tree to " << outBP << std::endl;
}

void AleOptimizer::saveSpeciesRootSupports() {
  assert(!_rootLikelihoods.isEmpty());
  auto newick = getSpeciesTree().getTree().getNewickString();
  PLLRootedTree treeLLR(newick, false);
  _rootLikelihoods.fillTree(treeLLR);
  auto outLLR =
      Paths::getSpeciesTreeFile(_outputDir, "species_tree_root_llr.newick");
  treeLLR.save(outLLR);
  // Logger::info << "save LLR root support tree to " << outLLR << std::endl;
  PLLRootedTree treeRELL(newick, false);
  _rootLikelihoods.fillTreeBootstraps(treeRELL);
  auto outRELL =
      Paths::getSpeciesTreeFile(_outputDir, "species_tree_root_rell.newick");
  treeRELL.save(outRELL);
  // Logger::info << "save RELL root support tree to " << outRELL << std::endl;
}

void AleOptimizer::saveRatesAndLL() {
  // save per-family likelihoods
  auto perFamilyLikelihoodPath =
      FileSystem::joinPaths(_outputDir, "per_fam_likelihoods.tsv");
  std::vector<unsigned int> localIndices;
  std::vector<double> localLikelihoods;
  for (unsigned int i = 0; i < getLocalFamilyNumber(); ++i) {
    auto famIndex = _geneTrees.getTrees()[i].familyIndex;
    auto ll = _evaluator->computeFamilyLikelihood(i);
    localIndices.push_back(famIndex);
    localLikelihoods.push_back(ll);
  }
  ParallelContext::barrier();
  std::vector<unsigned int> indices;
  std::vector<double> likelihoods;
  ParallelContext::concatenateHeterogeneousUIntVectors(localIndices, indices);
  ParallelContext::concatenateHeterogeneousDoubleVectors(localLikelihoods,
                                                         likelihoods);
  assert(indices.size() == _families.size());
  if (ParallelContext::getRank() == 0) {
    std::vector<ScoredFamily> familiesAndLLs;
    for (unsigned int i = 0; i < indices.size(); ++i) {
      familiesAndLLs.push_back(
          ScoredFamily(_families[indices[i]].name, likelihoods[i]));
    }
    std::sort(familiesAndLLs.begin(), familiesAndLLs.end());
    std::ofstream llOs(perFamilyLikelihoodPath);
    llOs << "family\tll" << std::endl;
    for (const auto &sf : familiesAndLLs) {
      llOs << sf.familyName << "\t" << sf.score << std::endl;
    }
    llOs.close();
  }
  // Logger::info << "save per-family likelihoods to " <<
  // perFamilyLikelihoodPath << std::endl;
  //  save the DTL rates
  auto parameterNames = _info.getParamTypes();
  auto ratesDir = FileSystem::joinPaths(_outputDir, "model_parameters");
  FileSystem::mkdir(ratesDir, true);
  ParallelContext::barrier();
  if (_info.perFamilyRates) {
    for (unsigned int i = 0; i < getLocalFamilyNumber(); ++i) {
      auto familyRatesPath = FileSystem::joinPaths(
          ratesDir, _geneTrees.getTrees()[i].name + "_rates.tsv");
      std::ofstream ratesOs(familyRatesPath);
      for (auto name : parameterNames) {
        if (name != parameterNames[0])
          ratesOs << "\t";
        ratesOs << name;
      }
      ratesOs << std::endl;
      const auto &parameters = getModelParameters()[i];
      assert(parameters.getParamTypeNumber() == parameterNames.size());
      for (unsigned int rate = 0; rate < parameterNames.size(); ++rate) {
        if (rate != 0)
          ratesOs << "\t";
        ratesOs << parameters.getParameter(0, rate);
      }
      ratesOs << std::endl;
      ratesOs.close();
    }
  } else {
    auto globalRatesPath =
        FileSystem::joinPaths(ratesDir, "per_species_rates.tsv");
    ParallelOfstream ratesOs(globalRatesPath, true);
    ratesOs << "species";
    for (auto name : parameterNames) {
      ratesOs << "\t" << name;
    }
    ratesOs << std::endl;
    const auto &parameters = getModelParameters()[0];
    assert(parameters.getParamTypeNumber() == parameterNames.size());
    for (auto node : getSpeciesTree().getTree().getNodes()) {
      ratesOs << node->label;
      for (unsigned int rate = 0; rate < parameterNames.size(); ++rate) {
        ratesOs << "\t" << parameters.getParameter(node->node_index, rate);
      }
      ratesOs << std::endl;
    }
    ratesOs.close();
  }
  // Logger::info << "save model rates to " << ratesDir << std::endl;
  ParallelContext::barrier();
}

void AleOptimizer::saveGeneConsensusTree(const std::string &geneSampleFile,
                                         const std::string &outputFile) {
  std::ifstream is(geneSampleFile);
  std::string line;
  std::vector<std::string> rtreeStrs;
  while (std::getline(is, line)) {
    if (line.size() > 2) {
      rtreeStrs.push_back(line);
    }
  }
  is.close();
  auto consRtreeStr = PLLRootedTree::buildConsensusTree(rtreeStrs, 0.50001);
  std::ofstream os(outputFile);
  os << consRtreeStr << std::endl;
  os.close();
}

void AleOptimizer::saveFamiliesTakingHighway(
    const Highway &highway, const VectorDouble &perFamilyTransfers,
    const std::string &directory) {
  std::vector<unsigned int> localIndices;
  for (unsigned int i = 0; i < getLocalFamilyNumber(); ++i) {
    auto famIndex = _geneTrees.getTrees()[i].familyIndex;
    localIndices.push_back(famIndex);
  }
  ParallelContext::barrier();
  std::vector<unsigned int> indices;
  std::vector<double> transfers;
  ParallelContext::concatenateHeterogeneousUIntVectors(localIndices, indices);
  ParallelContext::concatenateHeterogeneousDoubleVectors(perFamilyTransfers,
                                                         transfers);
  assert(indices.size() == _families.size());
  if (ParallelContext::getRank() == 0) {
    std::vector<ScoredFamily> scoredFamilies;
    for (unsigned int i = 0; i < indices.size(); ++i) {
      scoredFamilies.push_back(
          ScoredFamily(_families[indices[i]].name, transfers[i]));
    }
    std::sort(scoredFamilies.rbegin(), scoredFamilies.rend());
    auto outputFile = FileSystem::joinPaths(
        directory, std::string("highway_") + highway.src->label + "_to_" +
                       highway.dest->label + ".tsv");
    std::ofstream os(outputFile);
    os << "family\ttransfers" << std::endl;
    for (const auto &sf : scoredFamilies) {
      if (sf.score == 0.0) {
        break;
      }
      os << sf.familyName << "\t" << sf.score << std::endl;
    }
    os.close();
  }
  ParallelContext::barrier();
}

void AleOptimizer::reconcile(unsigned int samples) {
  assert(getCurrentStep() == AleStep::Reconciliation);
  if (samples == 0) {
    return;
  }
  Logger::timed << "[Reconciliation] Sampling reconciled gene trees ("
                << samples << " samples per gene family)" << std::endl;
  // Initiating directories
  auto recDir = FileSystem::joinPaths(_outputDir, "reconciliations");
  FileSystem::mkdir(recDir, true);
  auto allRecDir = FileSystem::joinPaths(recDir, "all");
  FileSystem::mkdir(allRecDir, true);
  auto summariesDir = FileSystem::joinPaths(recDir, "summaries");
  FileSystem::mkdir(summariesDir, true);
  auto originsDir = FileSystem::joinPaths(recDir, "origins");
  FileSystem::mkdir(originsDir, true);
  auto highwaysOutputDir = FileSystem::joinPaths(_outputDir, "highways");
  auto highwayFamiliesOutputDir =
      FileSystem::joinPaths(highwaysOutputDir, "accepted_transfers");
  if (FileSystem::dirExists(highwaysOutputDir)) {
    FileSystem::mkdir(highwayFamiliesOutputDir, true);
  }
  ParallelContext::barrier();
  Logger::timed << "[Reconciliation] Inferring reconciliations" << std::endl;
  const auto &localFamilies = _geneTrees.getTrees();
  std::vector<std::string> summarySpeciesEventCountsFiles;
  std::vector<std::string> summaryTransfersFiles;
  MatrixDouble perHighwayPerFamTransfers;
  const auto &highways = getTransferHighways();
  if (highways.size() && localFamilies.size()) {
    assert(FileSystem::dirExists(highwayFamiliesOutputDir));
    perHighwayPerFamTransfers =
        MatrixDouble(highways.size(), VectorDouble(localFamilies.size(), 0.0));
  }
  const auto labelToId = getSpeciesTree().getTree().getDeterministicLabelToId();
  const unsigned int N = labelToId.size();
  MatrixUint transferCounts(N, VectorUint(N, 0));
  VectorUint fromO(N, 0), fromS(N, 0), fromSButL(N, 0);
  for (unsigned int i = 0; i < localFamilies.size(); ++i) {
    const auto &familyName = localFamilies[i].name;
    std::vector<std::shared_ptr<Scenario>> scenarios;
    // Warning:
    // Using Random::getProba() in the sampling function makes
    // the random state inconsistent between the MPI ranks.
    // Call ParallelContext::makeRandConsistent() right after
    // all MPI ranks passed the loop
    _evaluator->sampleFamilyScenarios(i, samples, scenarios);
    assert(scenarios.size() == samples);
    // writing in the reconciliations/all/ dir
    auto geneTreesPath =
        FileSystem::joinPaths(allRecDir, familyName + "_samples.newick");
    ParallelOfstream geneTreesOs(geneTreesPath, false);
    auto geneTreesAlePath =
        FileSystem::joinPaths(allRecDir, familyName + "_samples.alerec");
    ParallelOfstream geneTreesAleOs(geneTreesAlePath, false);
    auto eventCountsFile =
        FileSystem::joinPaths(allRecDir, familyName + "_eventCounts.tsv");
    ParallelOfstream eventCountsOs(eventCountsFile, false);
    Scenario::writeEventCountsHeader(eventCountsOs, true);
    auto speciesEventCountsFile = FileSystem::joinPaths(
        allRecDir, familyName + "_speciesEventCounts.tsv");
    ParallelOfstream speciesEventCountsOs(speciesEventCountsFile, false);
    Scenario::writePerSpeciesEventCountsHeader(speciesEventCountsOs, true);
    auto transfersFile =
        FileSystem::joinPaths(allRecDir, familyName + "_transfers.tsv");
    ParallelOfstream transfersOs(transfersFile, false);
    Scenario::writeTransfersHeader(transfersOs, true);
    for (unsigned int sample = 0; sample < samples; ++sample) {
      auto geneTreeXMLPath = FileSystem::joinPaths(
          allRecDir, familyName + "_sample_" + std::to_string(sample) + ".xml");
      const auto &scenario = *scenarios[sample];
      scenario.saveReconciliation(geneTreesOs,
                                  ReconciliationFormat::NewickEvents);
      scenario.saveReconciliation(geneTreesAleOs, ReconciliationFormat::ALE);
      scenario.saveReconciliation(geneTreeXMLPath,
                                  ReconciliationFormat::RecPhyloXML, false);
      scenario.saveEventCounts(eventCountsOs, sample);
      scenario.savePerSpeciesEventCounts(speciesEventCountsOs, sample);
      scenario.saveTransfers(transfersOs, sample);
      scenario.countOrigins(labelToId, fromO, fromS, fromSButL, transferCounts);
      for (unsigned int hi = 0; hi < highways.size(); ++hi) {
        auto hiTransfers = scenario.countTransfers(highways[hi].src->label,
                                                   highways[hi].dest->label);
        perHighwayPerFamTransfers[hi][i] += static_cast<double>(hiTransfers);
      }
    }
    for (unsigned int hi = 0; hi < highways.size(); ++hi) {
      perHighwayPerFamTransfers[hi][i] /= static_cast<double>(samples);
    }
    geneTreesOs.close();
    geneTreesAleOs.close();
    eventCountsOs.close();
    speciesEventCountsOs.close();
    transfersOs.close();
    // writing in the reconciliations/summaries/ dir
    auto consensusFile = FileSystem::joinPaths(
        summariesDir, familyName + "_consensus_50.newick");
    saveGeneConsensusTree(geneTreesPath, consensusFile);
    auto meanSpeciesEventCountsFile = FileSystem::joinPaths(
        summariesDir, familyName + "_meanSpeciesEventCounts.tsv");
    Scenario::mergePerSpeciesEventCounts(
        getSpeciesTree().getTree(), meanSpeciesEventCountsFile,
        {speciesEventCountsFile}, false, true, samples);
    summarySpeciesEventCountsFiles.push_back(meanSpeciesEventCountsFile);
    auto meanTransfersFile =
        FileSystem::joinPaths(summariesDir, familyName + "_meanTransfers.tsv");
    Scenario::mergeTransfers(getSpeciesTree().getTree(), meanTransfersFile,
                             {transfersFile}, false, true, samples);
    summaryTransfersFiles.push_back(meanTransfersFile);
  }
  ParallelContext::barrier();
  ParallelContext::makeRandConsistent();
  Logger::timed << "[Reconciliation] Exporting reconciliation summaries"
                << std::endl;
  // export total per-branch event counts
  auto totalSpeciesEventCountsFile =
      FileSystem::joinPaths(recDir, "totalSpeciesEventCounts.tsv");
  Scenario::mergePerSpeciesEventCounts(
      getSpeciesTree().getTree(), totalSpeciesEventCountsFile,
      summarySpeciesEventCountsFiles, true, false);
  // export total pairwise transfer counts
  auto totalTransfersFile = FileSystem::joinPaths(recDir, "totalTransfers.tsv");
  Scenario::mergeTransfers(getSpeciesTree().getTree(), totalTransfersFile,
                           summaryTransfersFiles, true, false);
  // export origins
  Scenario::saveOriginsGlobal(getSpeciesTree().getTree(), fromO, fromS,
                              fromSButL, transferCounts, originsDir, samples);
  // export highway information
  for (unsigned int hi = 0; hi < highways.size(); ++hi) {
    saveFamiliesTakingHighway(highways[hi], perHighwayPerFamTransfers[hi],
                              highwayFamiliesOutputDir);
  }
  assert(ParallelContext::isRandConsistent());
  Logger::timed << "Reconciliation output directory: " << recDir << std::endl;
}

void AleOptimizer::saveBestHighways(
    const std::vector<ScoredHighway> &scoredHighways,
    const std::string &outputFile) {
  // Logger::info << "save highways to " << outputFile << std::endl;
  assert(scoredHighways.size());
  ParallelOfstream os(outputFile, true);
  os << "src\tdest\trate\tllDiff" << std::endl;
  for (const auto &scoredHighway : scoredHighways) {
    os << scoredHighway.highway.src->label << "\t"
       << scoredHighway.highway.dest->label << "\t"
       << scoredHighway.highway.proba << "\t" << scoredHighway.score
       << std::endl;
  }
  os.close();
  ParallelContext::barrier();
}

void AleOptimizer::inferHighways(const std::string &highwayCandidateFile,
                                 unsigned int highwayCandidatesStep1,
                                 unsigned int highwayCandidatesStep2) {
  // let's infer highways of transfers!
  assert(getCurrentStep() == AleStep::Highways);
  auto highwaysOutputDir = getHighwaysOutputDir();
  // Step 1: select initial candidates
  auto candidateHighwayOutput =
      FileSystem::joinPaths(highwaysOutputDir, "candidate_highways.tsv");
  std::vector<ScoredHighway> candidateHighways;
  if (highwayCandidateFile.size()) {
    // the user sets the candidates
    auto highways = HighwayCandidateParser::parse(highwayCandidateFile,
                                                  getSpeciesTree().getTree());
    Highways::getSortedCandidatesFromList(*this, highways, candidateHighways);
  } else {
    // automatically search for candidates
    Highways::getCandidateHighways(*this, candidateHighways,
                                   highwayCandidatesStep1);
  }
  if (!candidateHighways.size()) {
    Logger::timed << "No candidate highways found!" << std::endl;
    return;
  }
  FileSystem::mkdir(highwaysOutputDir, true);
  saveBestHighways(candidateHighways, candidateHighwayOutput);
  // Step 2: candidate filtering. We add each highway candidate individually,
  // set a small highway probability and keep the highway if the likelihood
  // improves. We also sort the highways by likelihood and keep the
  // int(highwayCandidatesStep2) best of them
  std::vector<ScoredHighway> filteredHighways;
  Highways::filterCandidateHighways(*this, candidateHighways, filteredHighways,
                                    highwayCandidatesStep2);
  if (!filteredHighways.size()) {
    Logger::timed << "No candidate highways passed the filtering!" << std::endl;
    return;
  }
  // Step 3: optimize all the filtered highways together
  auto acceptedHighwayOutput =
      FileSystem::joinPaths(highwaysOutputDir, "accepted_highways.tsv");
  std::vector<ScoredHighway> acceptedHighways;
  Highways::optimizeAllHighways(*this, filteredHighways, acceptedHighways,
                                true);
  assert(acceptedHighways.size()); // there must be some, since we can get here
  saveBestHighways(acceptedHighways, acceptedHighwayOutput);
  Logger::timed << "Highway output directory: " << highwaysOutputDir
                << std::endl;
}
