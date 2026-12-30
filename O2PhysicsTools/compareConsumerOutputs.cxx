/*
* ============================================================
* compareConsumerOutputs.cxx
* The purpose of this code is to check if some renames, simplifications and condensing I've made in a
* large commit (close to the twelfth of October, 2026) didn't break my histograms. Better than checking by eye!
* Not sure if this will ever come in hand later, but it is the main review tool of that commit.
* - Some technical description:
* Object-by-object regression check between two consumer outputs: one produced before a code change,
* one after. Every histogram and profile is compared bin by bin, flows included. Plain histograms are
* compared on contents and errors, profiles on their raw accumulators (sum of w*y, sum of w*y^2, bin
* entries, sum of w^2). Titles, axis titles and bin labels are compared too, but reported apart: a title
* fix is not a content change. A THnSparse (the TemplateInputs/ of the consumer) is compared bin by bin too, on contents and
* errors: its bins are matched by their coordinates, since their order in memory is the order in which they were filled.
* Objects of any other class cannot be compared here. They are listed, and the result is then never IDENTICAL.
* (The closure of the post-processing macros is another test: RingPol_RAW_LocalHelpers/closure/)
*
* Usage:
*   root -l -b -q 'compareConsumerOutputs.cxx("before.root", "after.root")'
*   root -l -b -q 'compareConsumerOutputs.cxx("before.root", "after.root", "nameMap.txt", 1e-12)'
*   root -l -b -q 'compareConsumerOutputs.cxx("before.root", "after.root", "", 0., true)'   <-- random proxies, see below
* A concrete example: ~/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer $> root -l -b -q \ 
* '/home/users/cicerodm/PhD_codes/O2PhysicsTools/compareConsumerOutputs.cxx("ConsumerResults_JustLambda_useRingZ_analysisCuts.root", "ConsumerResults_JustLambda_useRingZ_analysisCuts.root")'
* Or using the actual map in full:
* ~/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer $> root -l -b -q '/home/users/cicerodm/PhD_codes/O2PhysicsTools/compareConsumerOutputs.cxx("/home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer-BeforeMajorCondensingAndSimplification/ConsumerResults_JustLambda.root", "/home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer/ConsumerResults_JustLambda.root", "/home/users/cicerodm/PhD_codes/O2PhysicsTools/compareConsumerOutputs-nameMap_S3.txt")'
* Adding some tolerance to that:
* ~/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer $> root -l -b -q '/home/users/cicerodm/PhD_codes/O2PhysicsTools/compareConsumerOutputs.cxx("/home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer-BeforeMajorCondensingAndSimplification/ConsumerResults_JustLambda.root", "/home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer/ConsumerResults_JustLambda.root", "/home/users/cicerodm/PhD_codes/O2PhysicsTools/compareConsumerOutputs-nameMap_S3.txt", 1e-14)' 
* nameMap (optional): one "oldPath newPath" pair per line, paths relative to the file root. A newPath
*   of "-" marks an object that is expected to disappear. Lines starting with "#" are comments.
*   Objects not listed are expected at the same path in both files.
*   One map serves every config: entries whose old path is absent (a family switched off, an object booked
*   only in some modes) are listed for information but do not decide the verdict. A typo cannot hide there,
*   because the misspelt object then shows up as MISSING (old-path typo) or as MISSING plus EXTRA (new-path typo).
* relTol (optional, default 0): relative tolerance per bin. 0 means bit-exact.
* randomProxies (optional, default false): for the configs whose proxies are random (mixed events, random or rotated jets...). Two
*   runs of the same code then never give the same numbers, so the objects that differ are compared within their errors:
*     - Every bin gives a pull, (after - before) / sqrt(error_before^2 + error_after^2): the content of a histogram, the mean of a
*       profile and its entries. Both runs have the same Lambdas, but two rings of one Lambda around unrelated jets are nearly
*       uncorrelated, so adding the errors in quadrature is right for the rings. For counts it is an upper limit, and their pulls
*       come out narrower than a Gaussian.
*     - Bins with less than about 20 entries do not have Gaussian errors. Those of a histogram are added into one, and those of a
*       profile are left out. A THnSparse has too few entries per bin, so it is compared through its projections, the worst of them.
*     - An object is SUSPICIOUS when its pulls are too improbable: all together (chi2), the largest one, or their sum, which shows a
*       small shift of every bin to the same side. The threshold is such that a correct pair of files has 1% of probability of
*       having any such object.
*   What does not depend on the proxies (the Lambda masses, the event selection...) must still be IDENTICAL, and is counted apart.
*   A small bias can hide within the errors, so this is a weaker test: check the nominal config first, which has nothing random.
* (This nameMap is *the* list for the original comparison this was made for in 10/2026)
*
* Needs only ROOT. Smoke test: compare a file against itself, which must print IDENTICAL.
* ============================================================
*/

#include <TArrayD.h>
#include <TAxis.h>
#include <TClass.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <THnBase.h>
#include <TKey.h>
#include <TMath.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// Long lists are cut at this many lines per category, with the total count printed after them:
// a wrong name map can otherwise flood the terminal with hundreds of "missing" lines.
constexpr size_t kMaxPrintedPerCategory = 100;

// With random proxies: the variance of a difference (for counts, the entries of both files) below which a bin is not Gaussian enough,
// and the probability that a correct pair of files has any suspicious object.
constexpr double kMinVarianceForPull = 20.;
constexpr double kFalseAlarmProbability = 0.01;

/// @brief How far apart the two versions of one object are, in units of the error of each bin.
struct PullSummary {
  std::string tag;
  double chi2 = 0.;
  long nBins = 0;    // Bins with a pull
  long nBeyond2 = 0; // Of those, the ones beyond 2 and 3 sigma
  long nBeyond3 = 0;
  long nLeftOut = 0; // Bins of a profile with too few entries
  double maxPull = 0.;
  std::string maxPullCell;
  double sum = 0.; // Of the pulls of the contents or means, and how many there are. Not of the entries of a profile
  long nSummed = 0;
  double probability = 1.;

  void Add(double difference, double variance, const std::string& cell, bool isEntries = false)
  {
    const double pull = difference / std::sqrt(variance); // Without errors, any difference gives an infinite pull
    if (difference == 0. && !(variance > 0.)) return;     // Nothing there
    chi2 += pull * pull;
    nBins++;
    if (!isEntries) {
      sum += pull;
      nSummed++;
    }
    nBeyond2 += !(std::fabs(pull) <= 2.);
    nBeyond3 += !(std::fabs(pull) <= 3.);
    if (!(std::fabs(pull) <= std::fabs(maxPull))) { // Written so that a NaN counts as the largest
      maxPull = pull;
      maxPullCell = cell;
    }
  }

  /// @brief The shift common to all bins, in sigma.
  double Shift() const { return nSummed ? sum / std::sqrt(nSummed) : 0.; }

  /// @brief The smallest of three probabilities, times three for having tried them all: of the chi2, of the largest pull among
  ///        nBins, and of the common shift.
  void SetProbability()
  {
    if (nBins == 0) return;
    if (!std::isfinite(chi2)) {
      probability = 0.;
      return;
    }
    const double probabilityOfMax = -std::expm1(nBins * std::log1p(-TMath::Erfc(std::fabs(maxPull) / std::sqrt(2.))));
    const double probabilityOfShift = TMath::Erfc(std::fabs(Shift()) / std::sqrt(2.));
    probability = std::min(1., 3. * std::min({TMath::Prob(chi2, nBins), probabilityOfMax, probabilityOfShift}));
  }
};

/// @brief Everything the comparison found, sorted into categories that mean different things.
struct RegressionReport {
  std::vector<std::string> contentDiffs;        // Same object, same binning, different numbers: the category that matters
  std::vector<std::string> structureDiffs;      // Different class, dimension or binning: the bins cannot even be compared
  std::vector<std::string> labelDiffs;          // Titles, axis titles or bin labels only
  std::vector<std::string> missing;             // Expected in "after" (same or mapped path), not found there
  std::vector<std::string> unexpectedSurvivors; // Mapped to "-" but still present in "after" at the same path
  std::vector<std::string> extra;               // In "after" only, with nothing in "before" mapping to them
  std::vector<std::string> unusedMapEntries;    // Name-map lines whose old path does not exist in "before" (informational)
  std::vector<std::string> notCompared;         // Objects of a class that this macro does not know
  std::vector<PullSummary> pulls;               // With random proxies: the objects that differ, compared within their errors
  int nIdentical = 0;
  int nRemovedAsExpected = 0;
  double maxRelDiff = 0.;
  std::string maxRelDiffPath;
};

// ------------------------------------------------------------
// Input
// ------------------------------------------------------------

/// @brief Collects the path of every object that can be compared below dir, recursively. The others go to notCompared.
/// Only the newest cycle of each key is taken, as a plain Get() would.
void CollectPaths(TDirectory* dir, const std::string& prefix, std::set<std::string>& paths, std::vector<std::string>& notCompared)
{
  if (!dir) return;
  std::set<std::string> seenNames; // GetListOfKeys() lists the newest cycle first
  TIter next(dir->GetListOfKeys());
  while (TKey* key = static_cast<TKey*>(next())) {
    const std::string name = key->GetName();
    if (!seenNames.insert(name).second) continue;
    TClass* cls = TClass::GetClass(key->GetClassName());
    const std::string path = prefix.empty() ? name : prefix + "/" + name;
    if (cls && cls->InheritsFrom(TDirectory::Class())) {
      CollectPaths(dir->GetDirectory(name.c_str()), path, paths, notCompared);
    } else if (cls && (cls->InheritsFrom(TH1::Class()) || cls->InheritsFrom(THnBase::Class()))) { // TH1, TH2, TH3, every profile, and THnSparse
      paths.insert(path);
    } else {
      notCompared.push_back(path + " (" + key->GetClassName() + ")");
    }
  }
}

/// @brief Reads the optional "oldPath newPath" map. Sets ok = false on malformed or duplicated lines.
std::map<std::string, std::string> LoadNameMap(const char* mapPath, bool& ok)
{
  std::map<std::string, std::string> nameMap;
  ok = true;
  if (!mapPath || mapPath[0] == '\0') return nameMap;

  std::ifstream in(mapPath);
  if (!in) {
    std::cerr << " ERROR: cannot open name map " << mapPath << std::endl;
    ok = false;
    return nameMap;
  }
  std::string line;
  int lineNumber = 0;
  while (std::getline(in, line)) {
    ++lineNumber;
    std::istringstream fields(line);
    std::string oldPath, newPath, trailing;
    if (!(fields >> oldPath) || oldPath[0] == '#') continue; // Blank line or comment
    if (!(fields >> newPath) || (fields >> trailing)) {
      std::cerr << " ERROR: name map line " << lineNumber << " is not \"oldPath newPath\": " << line << std::endl;
      ok = false;
      continue;
    }
    if (!nameMap.emplace(oldPath, newPath).second) {
      std::cerr << " ERROR: name map line " << lineNumber << " repeats the old path " << oldPath << std::endl;
      ok = false;
    }
  }
  return nameMap;
}

// ------------------------------------------------------------
// Comparison helpers
// ------------------------------------------------------------

/// @brief Relative difference, symmetric in a and b. Exactly zero when bit-identical, two NaNs included.
/// NaN against a number returns NaN, which every "<= tolerance" test then rejects.
double RelDiff(double a, double b)
{
  if (a == b) return 0.;
  if (std::isnan(a) && std::isnan(b)) return 0.;
  return std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b)); // The scale is > 0 here, since a != b
}

/// @brief True for TProfile, TProfile2D and TProfile3D.
bool IsProfile(const TH1* h)
{
  return h->InheritsFrom(TProfile::Class()) || h->InheritsFrom(TProfile2D::Class()) || h->InheritsFrom(TProfile3D::Class());
}

/// @brief Bin entries of a profile cell (sum of weights), whichever the profile dimension.
double ProfileEntries(TH1* h, int cell)
{
  if (auto* p1 = dynamic_cast<TProfile*>(h)) return p1->GetBinEntries(cell);
  if (auto* p2 = dynamic_cast<TProfile2D*>(h)) return p2->GetBinEntries(cell);
  if (auto* p3 = dynamic_cast<TProfile3D*>(h)) return p3->GetBinEntries(cell);
  return 0.;
}

/// @brief Sum of w^2 of a profile cell. Zero when the profile was never filled with weights (array not allocated).
double ProfileSumW2(TH1* h, int cell)
{
  const TArrayD* arr = nullptr;
  if (auto* p1 = dynamic_cast<TProfile*>(h)) arr = p1->GetBinSumw2();
  else if (auto* p2 = dynamic_cast<TProfile2D*>(h)) arr = p2->GetBinSumw2();
  else if (auto* p3 = dynamic_cast<TProfile3D*>(h)) arr = p3->GetBinSumw2();
  return (arr && cell < arr->GetSize()) ? arr->At(cell) : 0.;
}

/// @brief Empty when both axes have the same bins and bit-identical edges, else a short description.
std::string CompareAxis(const TAxis* a, const TAxis* b, const char* axisName)
{
  if (a->GetNbins() != b->GetNbins())
    return Form("%s axis: %d vs %d bins", axisName, a->GetNbins(), b->GetNbins());
  for (int i = 1; i <= a->GetNbins() + 1; ++i) { // Low edge of bin N+1 is the upper edge of the axis
    if (a->GetBinLowEdge(i) != b->GetBinLowEdge(i))
      return Form("%s axis: edge %d is %.17g vs %.17g", axisName, i, a->GetBinLowEdge(i), b->GetBinLowEdge(i));
  }
  return "";
}

/// @brief Empty when titles, axis titles and bin labels all agree, else the first difference found.
std::string CompareLabels(TH1* a, TH1* b)
{
  if (std::string(a->GetTitle()) != b->GetTitle())
    return Form("title \"%s\" vs \"%s\"", a->GetTitle(), b->GetTitle());
  const TAxis* axesA[3] = {a->GetXaxis(), a->GetYaxis(), a->GetZaxis()};
  const TAxis* axesB[3] = {b->GetXaxis(), b->GetYaxis(), b->GetZaxis()};
  const char* axisNames[3] = {"x", "y", "z"};
  for (int k = 0; k < a->GetDimension(); ++k) {
    if (std::string(axesA[k]->GetTitle()) != axesB[k]->GetTitle())
      return Form("%s axis title \"%s\" vs \"%s\"", axisNames[k], axesA[k]->GetTitle(), axesB[k]->GetTitle());
    for (int i = 1; i <= axesA[k]->GetNbins(); ++i) {
      if (std::string(axesA[k]->GetBinLabel(i)) != axesB[k]->GetBinLabel(i))
        return Form("%s axis bin %d label \"%s\" vs \"%s\"", axisNames[k], i, axesA[k]->GetBinLabel(i), axesB[k]->GetBinLabel(i));
    }
  }
  return "";
}

/// @brief The differences found so far between the two versions of one object.
struct DifferenceTracker {
  double relTol = 0.;
  double objectMaxRel = 0.;
  std::string firstDiff;
  std::string maxRelCell; // Where the largest relative difference sits (usually not the first differing cell)
  // Per quantity: the largest absolute difference and the largest |value| of the object, so a difference can also be judged
  // against the scale of the whole object (a bin whose sum is close to zero makes the per-cell relative difference blow up):
  double maxAbsDiff[4] = {0., 0., 0., 0.};
  double maxAbsValue[4] = {0., 0., 0., 0.};

  /// @param cell Where the values are. A function, since it is only needed (and slow to write) for the cells that differ
  template <typename CellName>
  void Compare(int quantity, const char* quantityName, const CellName& cell, double valueA, double valueB)
  {
    const double rel = RelDiff(valueA, valueB);
    const bool isLargest = std::isnan(rel) || rel > objectMaxRel;
    const bool isFirst = firstDiff.empty() && !(rel <= relTol);
    if (isLargest || isFirst) {
      std::ostringstream msg;
      msg << std::setprecision(17) << cell() << ", " << quantityName << ": " << valueA << " vs " << valueB;
      if (isLargest) {
        objectMaxRel = std::isnan(rel) ? INFINITY : rel;
        maxRelCell = msg.str();
      }
      if (isFirst) firstDiff = msg.str();
    }
    maxAbsDiff[quantity] = std::max(maxAbsDiff[quantity], std::fabs(valueA - valueB));
    maxAbsValue[quantity] = std::max(maxAbsValue[quantity], std::max(std::fabs(valueA), std::fabs(valueB)));
  }

  /// @brief Total entries is a separate counter in ROOT, so it is checked on its own.
  void CompareEntries(double entriesA, double entriesB)
  {
    if (!firstDiff.empty() || RelDiff(entriesA, entriesB) <= relTol) return;
    std::ostringstream msg;
    msg << std::setprecision(17) << "GetEntries(): " << entriesA << " vs " << entriesB;
    firstDiff = msg.str();
  }

  /// @brief The message of the CONTENT DIFFERENCES category.
  std::string Message(const std::string& tag) const
  {
    // Largest difference against the scale of the object, over the compared quantities:
    double objectScaleRel = 0.;
    for (int q = 0; q < 4; ++q) {
      if (maxAbsValue[q] > 0.) objectScaleRel = std::max(objectScaleRel, maxAbsDiff[q] / maxAbsValue[q]);
    }
    std::ostringstream msg;
    msg << tag << ": first difference at " << firstDiff << "\n       max relative difference " << std::setprecision(3) << objectMaxRel;
    if (maxRelCell != firstDiff) msg << " (at " << maxRelCell << ")";
    msg << std::setprecision(3) << "\n       max difference relative to the object's largest value: " << objectScaleRel;
    return msg.str();
  }
};

/// @brief The pulls of every bin of two histograms or profiles, for random proxies (see the header).
/// @param where Added to the position of the largest pull, e.g. which projection this is.
void AddPulls(TH1* a, TH1* b, const std::string& where, PullSummary& pulls)
{
  const bool isProfile = IsProfile(a);
  double restDifference = 0., restVariance = 0.; // The bins with few entries, added into one
  for (int cell = 0; cell < a->GetNcells(); ++cell) {
    const std::string cellName = where + "cell " + std::to_string(cell);
    double entriesDifference = b->GetBinContent(cell) - a->GetBinContent(cell);
    double entriesVariance = std::pow(a->GetBinError(cell), 2) + std::pow(b->GetBinError(cell), 2);
    if (isProfile) {
      const double nA = ProfileEntries(a, cell), nB = ProfileEntries(b, cell);
      if (std::min(nA, nB) >= kMinVarianceForPull) {
        pulls.Add(entriesDifference, entriesVariance, cellName + ", mean"); // So far, these are the mean and its error
      } else if (nA + nB > 0.) {
        pulls.nLeftOut++;
      }
      entriesDifference = nB - nA;
      entriesVariance = nA + nB;
    }
    if (std::isfinite(entriesVariance) && entriesVariance < kMinVarianceForPull) {
      restDifference += entriesDifference;
      restVariance += entriesVariance;
    } else {
      pulls.Add(entriesDifference, entriesVariance, cellName + (isProfile ? ", entries" : ""), isProfile);
    }
  }
  if (restVariance > 0.) pulls.Add(restDifference, restVariance, where + "the sum of the bins with few entries", isProfile);
}

/// @brief Files the outcome of a pair in the report: identical, different, or, with random proxies, its pulls.
void FileOutcome(const std::string& tag, const DifferenceTracker& differences, const std::string& labelDiff, PullSummary* pulls, RegressionReport& report)
{
  if (!labelDiff.empty()) report.labelDiffs.push_back(tag + ": " + labelDiff);
  if (differences.firstDiff.empty()) {
    if (labelDiff.empty()) report.nIdentical++;
  } else if (pulls) {
    pulls->tag = tag;
    report.pulls.push_back(*pulls);
    return; // Differences are expected here, so they do not count for the largest one
  } else {
    report.contentDiffs.push_back(differences.Message(tag));
  }
  if (differences.objectMaxRel > report.maxRelDiff) {
    report.maxRelDiff = differences.objectMaxRel;
    report.maxRelDiffPath = tag;
  }
}

/// @brief Compares one pair of histograms or profiles and files the outcome in the report.
void CompareObjects(TH1* a, TH1* b, const std::string& pathA, const std::string& pathB,
                    double relTol, bool randomProxies, RegressionReport& report)
{
  const std::string tag = (pathA == pathB) ? pathA : pathA + " --> " + pathB;

  // --- Structure: nothing below makes sense if the cells do not correspond ---
  if (std::string(a->ClassName()) != b->ClassName()) {
    report.structureDiffs.push_back(tag + ": class " + a->ClassName() + " vs " + b->ClassName());
    return;
  }
  const TAxis* axesA[3] = {a->GetXaxis(), a->GetYaxis(), a->GetZaxis()};
  const TAxis* axesB[3] = {b->GetXaxis(), b->GetYaxis(), b->GetZaxis()};
  const char* axisNames[3] = {"x", "y", "z"};
  for (int k = 0; k < a->GetDimension(); ++k) {
    const std::string axisDiff = CompareAxis(axesA[k], axesB[k], axisNames[k]);
    if (!axisDiff.empty()) {
      report.structureDiffs.push_back(tag + ": " + axisDiff);
      return;
    }
  }

  // --- Content: every cell, flows included ---
  // Profiles are compared on their raw accumulators rather than on mean and error, since equal means
  // can hide different entries, and a refactor that changes the entries is exactly what this must catch.
  const bool isProfile = IsProfile(a);
  const TArrayD* sumWyA = isProfile ? dynamic_cast<const TArrayD*>(a) : nullptr; // Profiles derive from TArrayD
  const TArrayD* sumWyB = isProfile ? dynamic_cast<const TArrayD*>(b) : nullptr;
  const TArrayD* sumWy2A = a->GetSumw2(); // For a profile, fSumw2 holds the sum of w*y^2
  const TArrayD* sumWy2B = b->GetSumw2();

  DifferenceTracker differences;
  differences.relTol = relTol;
  for (int cell = 0; cell < a->GetNcells(); ++cell) {
    auto cellName = [cell]() { return "cell " + std::to_string(cell); };
    if (isProfile) {
      differences.Compare(0, "sum of w*y", cellName, sumWyA->At(cell), sumWyB->At(cell));
      differences.Compare(1, "sum of w*y^2", cellName, (cell < sumWy2A->GetSize()) ? sumWy2A->At(cell) : 0., (cell < sumWy2B->GetSize()) ? sumWy2B->At(cell) : 0.);
      differences.Compare(2, "bin entries", cellName, ProfileEntries(a, cell), ProfileEntries(b, cell));
      differences.Compare(3, "sum of w^2", cellName, ProfileSumW2(a, cell), ProfileSumW2(b, cell));
    } else {
      differences.Compare(0, "content", cellName, a->GetBinContent(cell), b->GetBinContent(cell));
      differences.Compare(1, "error", cellName, a->GetBinError(cell), b->GetBinError(cell));
    }
  }
  differences.CompareEntries(a->GetEntries(), b->GetEntries());

  PullSummary pulls;
  if (randomProxies && !differences.firstDiff.empty()) {
    AddPulls(a, b, "", pulls);
    pulls.SetProbability();
  }
  FileOutcome(tag, differences, CompareLabels(a, b), randomProxies ? &pulls : nullptr, report);
}

/// @brief The same for a THnSparse (or a THn).
void CompareObjects(THnBase* a, THnBase* b, const std::string& pathA, const std::string& pathB,
                    double relTol, bool randomProxies, RegressionReport& report)
{
  const std::string tag = (pathA == pathB) ? pathA : pathA + " --> " + pathB;

  // --- Structure ---
  const int nAxes = a->GetNdimensions();
  std::string structureDiff;
  if (std::string(a->ClassName()) != b->ClassName()) structureDiff = std::string("class ") + a->ClassName() + " vs " + b->ClassName();
  else if (nAxes != b->GetNdimensions()) structureDiff = std::to_string(nAxes) + " vs " + std::to_string(b->GetNdimensions()) + " axes";
  for (int k = 0; k < nAxes && structureDiff.empty(); ++k) structureDiff = CompareAxis(a->GetAxis(k), b->GetAxis(k), Form("#%d", k));
  if (!structureDiff.empty()) {
    report.structureDiffs.push_back(tag + ": " + structureDiff);
    return;
  }

  // --- Content: the filled bins of each, matched by their coordinates ---
  DifferenceTracker differences;
  differences.relTol = relTol;
  std::vector<int> coordinates(nAxes);
  auto cellName = [&coordinates]() {
    std::string name = "bin (";
    for (size_t k = 0; k < coordinates.size(); ++k) name += (k ? ", " : "") + std::to_string(coordinates[k]);
    return name + ")";
  };
  for (Long64_t binA = 0; binA < a->GetNbins(); ++binA) {
    const double contentA = a->GetBinContent(binA, coordinates.data());
    const Long64_t binB = b->GetBin(coordinates.data(), false); // Negative if "after" never filled it, which is the same as empty
    differences.Compare(0, "content", cellName, contentA, binB < 0 ? 0. : b->GetBinContent(binB));
    differences.Compare(1, "error^2", cellName, a->GetBinError2(binA), binB < 0 ? 0. : b->GetBinError2(binB));
  }
  for (Long64_t binB = 0; binB < b->GetNbins(); ++binB) {
    const double contentB = b->GetBinContent(binB, coordinates.data());
    if (a->GetBin(coordinates.data(), false) >= 0) continue; // Compared above
    differences.Compare(0, "content", cellName, 0., contentB);
    differences.Compare(1, "error^2", cellName, 0., b->GetBinError2(binB));
  }
  differences.CompareEntries(a->GetEntries(), b->GetEntries());

  // --- Labels ---
  std::string labelDiff;
  if (std::string(a->GetTitle()) != b->GetTitle()) labelDiff = Form("title \"%s\" vs \"%s\"", a->GetTitle(), b->GetTitle());
  for (int k = 0; k < nAxes && labelDiff.empty(); ++k) {
    if (std::string(a->GetAxis(k)->GetTitle()) != b->GetAxis(k)->GetTitle())
      labelDiff = Form("axis #%d title \"%s\" vs \"%s\"", k, a->GetAxis(k)->GetTitle(), b->GetAxis(k)->GetTitle());
  }

  // --- Pulls: every axis against the last one, whose bins hold different quantities (the counts and the sums of TemplateInputs/).
  // The projections hold the same entries, so their pulls cannot be put together: each one is a test, and the worst one counts ---
  PullSummary pulls;
  if (randomProxies && !differences.firstDiff.empty()) {
    const int nProjections = std::max(1, nAxes - 1);
    for (int k = 0; k < nProjections; ++k) {
      const std::unique_ptr<TH1> projectionA(nAxes > 1 ? static_cast<TH1*>(a->Projection(nAxes - 1, k, "E")) : a->Projection(0, "E"));
      const std::unique_ptr<TH1> projectionB(nAxes > 1 ? static_cast<TH1*>(b->Projection(nAxes - 1, k, "E")) : b->Projection(0, "E"));
      projectionA->SetDirectory(nullptr);
      projectionB->SetDirectory(nullptr);
      PullSummary projection;
      AddPulls(projectionA.get(), projectionB.get(), Form("projection on axis #%d, ", k), projection);
      projection.SetProbability();
      if (k == 0 || projection.probability < pulls.probability) pulls = projection;
    }
    pulls.probability = std::min(1., nProjections * pulls.probability);
  }
  FileOutcome(tag, differences, labelDiff, randomProxies ? &pulls : nullptr, report);
}

// ------------------------------------------------------------
// Output
// ------------------------------------------------------------

/// @brief Prints one category, cut at kMaxPrintedPerCategory lines.
void PrintCategory(const std::string& heading, const std::vector<std::string>& lines)
{
  if (lines.empty()) return;
  std::cout << "\n " << heading << " (" << lines.size() << "):\n";
  for (size_t i = 0; i < lines.size() && i < kMaxPrintedPerCategory; ++i)
    std::cout << "   " << lines[i] << "\n";
  if (lines.size() > kMaxPrintedPerCategory)
    std::cout << "   ... and " << lines.size() - kMaxPrintedPerCategory << " more\n";
}

/// @brief With random proxies: the suspicious objects, then the distribution of all pulls. Returns the number of suspicious objects.
int PrintPulls(std::vector<PullSummary>& pulls)
{
  std::sort(pulls.begin(), pulls.end(), [](const PullSummary& a, const PullSummary& b) { return a.probability < b.probability; });
  const double threshold = kFalseAlarmProbability / std::max<size_t>(pulls.size(), 1); // Many objects are tested, so each one has to be stricter
  std::vector<std::string> suspicious, leastProbable;
  double chi2 = 0.;
  long nBins = 0, nBeyond2 = 0, nBeyond3 = 0, nLeftOut = 0;
  for (const PullSummary& object : pulls) {
    std::ostringstream msg;
    msg << std::setprecision(3) << object.tag << ": chi2/ndf = " << object.chi2 << "/" << object.nBins << ", largest pull " << std::showpos << object.maxPull
        << " (" << object.maxPullCell << "), common shift " << object.Shift() << std::noshowpos << " sigma, probability " << object.probability;
    if (object.probability < threshold) suspicious.push_back(msg.str());
    else if (leastProbable.size() < 5) leastProbable.push_back(msg.str());
    chi2 += object.chi2;
    nBins += object.nBins;
    nBeyond2 += object.nBeyond2;
    nBeyond3 += object.nBeyond3;
    nLeftOut += object.nLeftOut;
  }
  PrintCategory("SUSPICIOUS: further apart than their errors allow", suspicious);
  PrintCategory("The least probable of the others (informational)", leastProbable);
  if (nBins > 0) {
    std::cout << "\n Pulls of the " << pulls.size() << " objects that differ: " << nBins << " bins, RMS " << std::setprecision(3) << std::sqrt(chi2 / nBins)
              << ", beyond 2 sigma " << 100. * nBeyond2 / nBins << "% (Gaussian: 4.6%), beyond 3 sigma " << 100. * nBeyond3 / nBins << "% (0.27%)\n"
              << " (bins of several objects hold the same candidates, so these numbers are only a guide)\n";
    if (nLeftOut > 0) std::cout << " Bins of profiles left out for having few entries: " << nLeftOut << "\n";
  }
  return suspicious.size();
}

// ------------------------------------------------------------
// Main macro
// ------------------------------------------------------------
void compareConsumerOutputs(const char* beforePath, const char* afterPath, const char* nameMapPath = "", double relTol = 0., bool randomProxies = false)
{
  std::cout << "\n=======================================================\n";
  std::cout << " Consumer output regression check\n";
  std::cout << "=======================================================\n";
  std::cout << " Before : " << beforePath << "\n";
  std::cout << " After  : " << afterPath << "\n";
  std::cout << " Map    : " << ((nameMapPath && nameMapPath[0]) ? nameMapPath : "(none)") << "\n";
  std::cout << " relTol : " << relTol << (relTol > 0. ? "" : " (bit-exact)") << "\n";
  if (randomProxies) std::cout << " Random proxies: what differs is compared within its errors\n";

  bool mapOk = true;
  const std::map<std::string, std::string> nameMap = LoadNameMap(nameMapPath, mapOk);
  if (!mapOk) {
    std::cerr << " ERROR: fix the name map first, since a half-read map would report wrong differences." << std::endl;
    return;
  }

  TFile* fileA = TFile::Open(beforePath, "READ");
  TFile* fileB = TFile::Open(afterPath, "READ");
  if (!fileA || fileA->IsZombie() || !fileB || fileB->IsZombie()) {
    std::cerr << " ERROR: cannot open one of the input files." << std::endl;
    return;
  }

  RegressionReport report;
  std::set<std::string> pathsA, pathsB;
  std::vector<std::string> notComparedB;
  CollectPaths(fileA, "", pathsA, report.notCompared);
  CollectPaths(fileB, "", pathsB, notComparedB);
  for (const std::string& path : notComparedB) {
    if (std::find(report.notCompared.begin(), report.notCompared.end(), path) == report.notCompared.end()) report.notCompared.push_back(path);
  }
  std::cout << " Objects: " << pathsA.size() << " before, " << pathsB.size() << " after\n";

  std::set<std::string> matchedB; // "after" objects some "before" object was compared against

  for (const auto& entry : nameMap) {
    if (!pathsA.count(entry.first)) report.unusedMapEntries.push_back(entry.first);
  }

  for (const std::string& pathA : pathsA) {
    const auto mapped = nameMap.find(pathA);
    const std::string pathB = (mapped != nameMap.end()) ? mapped->second : pathA;

    if (pathB == "-") { // Expected removal
      if (pathsB.count(pathA)) {
        report.unexpectedSurvivors.push_back(pathA);
        matchedB.insert(pathA); // Reported once, here, and not again as "extra"
      } else {
        report.nRemovedAsExpected++;
      }
      continue;
    }
    if (!pathsB.count(pathB)) {
      report.missing.push_back((pathA == pathB) ? pathA : pathA + " --> " + pathB);
      continue;
    }
    matchedB.insert(pathB);

    TObject* objectA = fileA->Get(pathA.c_str());
    TObject* objectB = fileB->Get(pathB.c_str());
    TH1* hA = dynamic_cast<TH1*>(objectA);
    TH1* hB = dynamic_cast<TH1*>(objectB);
    THnBase* hnA = dynamic_cast<THnBase*>(objectA);
    THnBase* hnB = dynamic_cast<THnBase*>(objectB);
    if (hA && hB) {
      CompareObjects(hA, hB, pathA, pathB, relTol, randomProxies, report);
    } else if (hnA && hnB) {
      CompareObjects(hnA, hnB, pathA, pathB, relTol, randomProxies, report);
    } else {
      report.structureDiffs.push_back(pathA + ": class " + (objectA ? objectA->ClassName() : "unreadable") + " vs " + (objectB ? objectB->ClassName() : "unreadable"));
    }
    delete objectA; // Read objects belong to us, and deleting them keeps memory flat over thousands of objects
    delete objectB;
  }

  for (const std::string& pathB : pathsB) {
    if (!matchedB.count(pathB)) report.extra.push_back(pathB);
  }

  // --- Report ---
  PrintCategory("CONTENT DIFFERENCES", report.contentDiffs);
  PrintCategory("STRUCTURE DIFFERENCES (class or binning)", report.structureDiffs);
  PrintCategory("MISSING in after", report.missing);
  PrintCategory("EXPECTED REMOVALS still present", report.unexpectedSurvivors);
  PrintCategory("EXTRA in after (new objects)", report.extra);
  PrintCategory("NAME-MAP entries not found in before (informational: families off, mode-dependent bookings)", report.unusedMapEntries);
  PrintCategory("LABEL DIFFERENCES only (titles, axis titles, bin labels)", report.labelDiffs);
  PrintCategory("NOT COMPARED (neither a histogram nor a THnSparse)", report.notCompared);
  const int nSuspicious = PrintPulls(report.pulls);

  std::cout << "\n-------------------------------------------------------\n";
  std::cout << " Identical objects    : " << report.nIdentical << "\n";
  if (randomProxies) std::cout << " Within their errors  : " << report.pulls.size() - nSuspicious << ", and " << nSuspicious << " suspicious\n";
  std::cout << " Removed as expected  : " << report.nRemovedAsExpected << "\n";
  std::cout << " Max relative diff    : " << report.maxRelDiff
            << (report.maxRelDiffPath.empty() ? "" : "  (" + report.maxRelDiffPath + ")") << "\n";

  // Labels and unused map entries do not decide the verdict: a title fix is intended to show up there and nowhere else,
  // and a map entry for a family that is switched off has nothing to match.
  const bool identical = report.contentDiffs.empty() && report.structureDiffs.empty() && report.missing.empty() &&
                         report.unexpectedSurvivors.empty() && report.extra.empty() && report.notCompared.empty() && nSuspicious == 0;
  std::cout << " RESULT: " << (!identical ? "DIFFERENCES FOUND" : report.pulls.empty() ? "IDENTICAL" : "COMPATIBLE WITHIN ERRORS")
            << (report.labelDiffs.empty() ? "" : Form(" (plus %zu label-only differences)", report.labelDiffs.size()))
            << "\n=======================================================\n\n";

  fileA->Close();
  fileB->Close();
  delete fileA;
  delete fileB;
}
