#include "OptimizationClasses.hpp"

#include <algorithm>
#include <cassert>
#include <fstream>
#include <sstream>

#include <IO/Logger.hpp>
#include <parallelization/ParallelContext.hpp>
#include <trees/PLLRootedTree.hpp>
#include <util/RecModelInfo.hpp>

const char ORIGINATION_TYPE = 'O';

static void extractSpeciesToCatRecursive(
    corax_rnode_t *node, std::vector<unsigned int> &speciesToCat,
    unsigned int cat, const std::map<std::string, unsigned int> &labelToCat) {
  auto it = labelToCat.find(std::string(node->label));
  if (it != labelToCat.end()) {
    cat = it->second;
  }
  speciesToCat[node->node_index] = cat;
  if (node->left) {
    extractSpeciesToCatRecursive(node->left, speciesToCat, cat, labelToCat);
    extractSpeciesToCatRecursive(node->right, speciesToCat, cat, labelToCat);
  }
}

static void fillFromOptimizationClassFile(
    const std::string &optimizationClassFile,
    const std::unordered_set<std::string> &fixedCladeLabels,
    const std::vector<char> &allTypes, const std::string &rootLabel,
    std::map<char, std::map<std::string, unsigned int>> &labelToCat,
    unsigned int &classNumber) {
  std::ifstream is(optimizationClassFile);
  if (!is || is.peek() == std::ifstream::traits_type::eof()) {
    Logger::error << "Error: cannot open model parametrization file "
                  << optimizationClassFile << std::endl;
    ParallelContext::abort(1);
  }
  std::string line;
  unsigned int lineNumber = 0;
  std::unordered_set<std::string> seenLabels;
  while (std::getline(is, line)) {
    lineNumber++;
    std::istringstream iss(line);
    std::string speciesLabel;
    std::string paramTypes;
    std::string bufferStr;
    if (!(iss >> speciesLabel)) {
      Logger::error << "Error: cannot read species label at line " << lineNumber
                    << " in file " << optimizationClassFile << std::endl;
      ParallelContext::abort(1);
    }
    if (!seenLabels.insert(speciesLabel).second) {
      Logger::error << "Error: duplicate label " << speciesLabel << " in file "
                    << optimizationClassFile << std::endl;
      ParallelContext::abort(1);
    }
    if (speciesLabel == rootLabel) {
      Logger::error << "Error: root label " << speciesLabel << " in file "
                    << optimizationClassFile << " is not allowed (the root "
                    << "is by default in the 'others' class)" << std::endl;
      ParallelContext::abort(1);
    }
    if (fixedCladeLabels.find(speciesLabel) == fixedCladeLabels.end()) {
      Logger::error << "Error: label " << speciesLabel << " in file "
                    << optimizationClassFile << " does not correspond to "
                    << "any fixed species clade" << std::endl;
      ParallelContext::abort(1);
    }
    if (!(iss >> paramTypes)) {
      Logger::error << "Error: no parameter type (e.g. D, L, T...) for species "
                    << speciesLabel << " in file " << optimizationClassFile
                    << std::endl;
      ParallelContext::abort(1);
    }
    std::unordered_set<char> seenTypes;
    for (auto paramType : paramTypes) {
      if (!seenTypes.insert(paramType).second) {
        Logger::error << "Error: duplicate parameter type " << paramType
                      << " for species " << speciesLabel << " in file "
                      << optimizationClassFile << std::endl;
        ParallelContext::abort(1);
      }
      if (std::find(allTypes.begin(), allTypes.end(), paramType) ==
          allTypes.end()) {
        Logger::error << "Error: parameter type encoded with the letter "
                      << paramType << " in file " << optimizationClassFile
                      << " does not correspond to any parameter supported "
                      << "by the current reconciliation model" << std::endl;
        ParallelContext::abort(1);
      }
      labelToCat[paramType].insert({speciesLabel, classNumber});
      classNumber++;
    }
    if (iss >> bufferStr) {
      Logger::error << "Error: line " << lineNumber << " in file "
                    << optimizationClassFile << " contains an extra field"
                    << std::endl;
      ParallelContext::abort(1);
    }
  }
  is.close();
  auto it = labelToCat.find(ORIGINATION_TYPE);
  if (it != labelToCat.end() && it->second.size() < 2) {
    Logger::error << "Error: no parameter type " << ORIGINATION_TYPE
                  << " for any species in file " << optimizationClassFile
                  << ". Origination rates cannot be optimized, since all "
                  << "species share the same origination rate" << std::endl;
    ParallelContext::abort(1);
  }
}

static void fillFromAllSpecies(
    const std::unordered_set<std::string> &allSpeciesLabels,
    const std::vector<char> &allTypes, const std::string &rootLabel,
    std::map<char, std::map<std::string, unsigned int>> &labelToCat,
    unsigned int &classNumber) {
  for (const auto &speciesLabel : allSpeciesLabels) {
    if (speciesLabel == rootLabel) {
      // the root has already been added
      continue;
    }
    for (auto paramType : allTypes) {
      labelToCat[paramType].insert({speciesLabel, classNumber});
      classNumber++;
    }
  }
}

static void fillFromOriginations(
    const std::unordered_set<std::string> &allSpeciesLabels,
    const std::vector<char> &allTypes, const std::string &rootLabel,
    std::map<char, std::map<std::string, unsigned int>> &labelToCat,
    unsigned int &classNumber) {
  // origination probabilities must belong to the types to optimize
  assert(std::find(allTypes.begin(), allTypes.end(), ORIGINATION_TYPE) !=
         allTypes.end());
  for (const auto &speciesLabel : allSpeciesLabels) {
    if (speciesLabel == rootLabel) {
      // the root has already been added
      continue;
    }
    labelToCat[ORIGINATION_TYPE].insert({speciesLabel, classNumber});
    classNumber++;
  }
}

OptimizationClasses::OptimizationClasses(
    const PLLRootedTree &speciesTree,
    const ModelParametrization &parametrization,
    const std::string &optimizationClassFile, const RecModelInfo &info)
    : _allTypes(info.getParamTypes()), _classNumber(0) {
  auto N = speciesTree.getNodeNumber();
  std::string rootLabel(speciesTree.getRoot()->label);
  auto allSpeciesLabels = speciesTree.getLabels(false);
  auto fixedCladeLabels = speciesTree.getFixedCladeLabels();
  std::map<char, std::map<std::string, unsigned int>> labelToCat;
  for (unsigned int i = 0; i < _allTypes.size(); ++i) {
    auto paramType = _allTypes[i];
    _allTypeIndices.insert({paramType, i});
    _classes[paramType] = std::vector<unsigned int>(N, i);
    labelToCat[paramType] = std::map<std::string, unsigned int>();
    // add the root class for each type by default
    labelToCat[paramType].insert({rootLabel, _classNumber});
    _classNumber++;
  }
  switch (parametrization) {
  case ModelParametrization::GLOBAL:
  case ModelParametrization::PER_FAMILY:
    // nothing to be done
    break;
  case ModelParametrization::PER_SPECIES:
    fillFromAllSpecies(allSpeciesLabels, _allTypes, rootLabel, labelToCat,
                       _classNumber);
    break;
  case ModelParametrization::ORIGINATION_PER_SPECIES:
    fillFromOriginations(allSpeciesLabels, _allTypes, rootLabel, labelToCat,
                         _classNumber);
    break;
  case ModelParametrization::CUSTOM:
    fillFromOptimizationClassFile(optimizationClassFile, fixedCladeLabels,
                                  _allTypes, rootLabel, labelToCat,
                                  _classNumber);
    break;
  }
  for (auto paramType : _allTypes) {
    extractSpeciesToCatRecursive(speciesTree.getRoot(), _classes[paramType],
                                 labelToCat[paramType][rootLabel],
                                 labelToCat[paramType]);
  }
}

static bool normalizeParamType(char paramType) {
  return paramType == ORIGINATION_TYPE;
}

Parameters OptimizationClasses::getCompressedParameters(
    const Parameters &fullParameters) const {
  assert(_classNumber > 0);
  auto typeNumber = _allTypes.size();
  auto speciesNumber = _classes.at(_allTypes[0]).size();
  assert(fullParameters.dimensions() == typeNumber * speciesNumber);
  Parameters res(_classNumber);
  for (auto type : _allTypes) {
    auto typeIndex = _allTypeIndices.at(type);
    const auto &typeClasses = _classes.at(type);
    double norm = 1.0;
    if (normalizeParamType(type)) {
      norm = 0.0;
      for (unsigned int species = 0; species < speciesNumber; ++species) {
        norm += fullParameters[species * typeNumber + typeIndex];
      }
    }
    for (unsigned int species = 0; species < speciesNumber; ++species) {
      auto cat = typeClasses[species];
      res[cat] = fullParameters[species * typeNumber + typeIndex] / norm;
    }
  }
  return res;
}

Parameters OptimizationClasses::getFullParameters(
    const Parameters &compressedParameters) const {
  assert(_classNumber > 0);
  auto typeNumber = _allTypes.size();
  auto speciesNumber = _classes.at(_allTypes[0]).size();
  assert(compressedParameters.dimensions() == _classNumber);
  Parameters res(typeNumber * speciesNumber);
  for (auto type : _allTypes) {
    auto typeIndex = _allTypeIndices.at(type);
    const auto &typeClasses = _classes.at(type);
    double norm = 1.0;
    if (normalizeParamType(type)) {
      norm = 0.0;
      for (unsigned int species = 0; species < speciesNumber; ++species) {
        auto cat = typeClasses[species];
        norm += compressedParameters[cat];
      }
    }
    for (unsigned int species = 0; species < speciesNumber; ++species) {
      auto cat = typeClasses[species];
      res[species * typeNumber + typeIndex] = compressedParameters[cat] / norm;
    }
  }
  return res;
}
