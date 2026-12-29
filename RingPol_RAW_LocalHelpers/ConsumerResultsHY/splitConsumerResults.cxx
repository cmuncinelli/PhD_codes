/*
* ============================================================
* splitConsumerResults.cxx
* Splits the merged output of a Hyperloop consumer train into one file per species and configuration, with the names and
* the internal layout that the local consumer gives them. The post-processing macros then read them with no change:
*
*   lambdajetpolarizationionsderived_ringZ_id73069/...  ->  ConsumerResults_JustLambda_useRingZ.root
*                                                           lambdajetpolarizationionsderived/...
*
* The meaning of the wagon IDs and of the subwagon names comes from hy_wagons.conf. The species is also checked against the
* data: Lambdas have Armenteros alpha > 0 and AntiLambdas alpha < 0. That plot exists only in the configurations with
* analysis-level cuts, and one of them is enough to check the ID of the whole wagon.
*
* Nothing is written unless every folder is understood and no check fails. The files are written to a hidden folder first
* and renamed at the end, so that a macro never reads a half-written file.
*
* Usage: ./splitConsumerResults.exe <mergedFile> <outputDirectory> <hy_wagons.conf>
* (split_consumer_results.sh compiles and runs it)
* ============================================================
*/

#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "TClass.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH2.h"
#include "TKey.h"
#include "TSystem.h"

const std::string kTaskDir = "lambdajetpolarizationionsderived"; // The consumer's folder in a local output
const std::string kArmenterosPlot = "SelectionFlow/h2dArmenterosAnalysisCuts"; // x: alpha

struct WagonNames {
    std::map<std::string, std::string> species;   // Wagon ID -> "JustLambda", ...
    std::map<std::string, std::string> configTag; // Subwagon name ("" for none) -> "_analysisCuts", ...
};

struct SplitJob { std::string folder, wagonID, species, outputName; };

/// @brief Reads the species and subwagon lines of hy_wagons.conf. The other lines are not for this macro.
bool ReadWagonNames(const std::string& path, WagonNames& names) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Error: could not open " << path << "\n";
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream fields(line.substr(0, line.find('#')));
        std::string keyword, from, to;
        if (!(fields >> keyword >> from >> to)) continue;
        if (from == "-") from = "";
        if (to == "-") to = "";
        if (keyword == "species") names.species[from] = to;
        if (keyword == "subwagon") names.configTag[from] = to;
    }
    return true;
}

/// @brief "<kTaskDir>[_<subwagon>]_id<number>" --> subwagon and wagon ID. False if the name has another form.
bool ParseFolderName(const std::string& folder, std::string& subwagon, std::string& wagonID) {
    const size_t idPos = folder.rfind("_id");
    if (idPos == std::string::npos || idPos < kTaskDir.size()) return false;
    wagonID = folder.substr(idPos + 3);
    if (wagonID.empty() || wagonID.find_first_not_of("0123456789") != std::string::npos) return false;
    subwagon = folder.substr(kTaskDir.size(), idPos - kTaskDir.size());
    if (!subwagon.empty() && subwagon.front() == '_') subwagon.erase(0, 1);
    return true;
}

/// @brief Copies everything below a folder. Returns the number of objects copied, or -1 if any could not be.
int CopyFolder(TDirectory* from, TDirectory* to) {
    int nCopied = 0;
    std::set<std::string> done; // The keys of one name are its versions, the newest first: only that one counts
    for (TObject* entry : *from->GetListOfKeys()) {
        TKey* key = static_cast<TKey*>(entry);
        if (!done.insert(key->GetName()).second) continue;
        if (TClass::GetClass(key->GetClassName())->InheritsFrom(TDirectory::Class())) {
            TDirectory* subFolder = to->mkdir(key->GetName(), key->GetTitle());
            const int nBelow = subFolder ? CopyFolder(from->GetDirectory(key->GetName()), subFolder) : -1;
            if (nBelow < 0) return -1;
            nCopied += nBelow;
        } else {
            std::unique_ptr<TObject> object(key->ReadObj());
            to->cd();
            if (!object || object->Write(key->GetName(), TObject::kSingleKey) <= 0) {
                std::cerr << "Error: could not copy " << from->GetPath() << "/" << key->GetName() << "\n";
                return -1;
            }
            ++nCopied;
        }
    }
    return nCopied;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " <mergedFile> <outputDirectory> <hy_wagons.conf>\n";
        return 1;
    }
    const std::string mergedPath = argv[1], outputDir = argv[2], namesPath = argv[3];

    WagonNames names;
    if (!ReadWagonNames(namesPath, names)) return 1;

    std::unique_ptr<TFile> merged(TFile::Open(mergedPath.c_str(), "READ"));
    if (!merged || merged->IsZombie()) {
        std::cerr << "Error: could not open " << mergedPath << "\n";
        return 1;
    }

    // ---- 1. What each folder becomes ----
    std::vector<SplitJob> jobs;
    std::set<std::string> outputNames;
    std::set<std::string> seen; // As in CopyFolder: one entry per name
    bool ok = true;
    for (TObject* entry : *merged->GetListOfKeys()) {
        const std::string folder = entry->GetName();
        if (!seen.insert(folder).second) continue;
        if (folder.rfind(kTaskDir, 0) != 0) {
            std::cout << "  Not the consumer's, ignored: " << folder << "\n";
            continue;
        }
        std::string subwagon, wagonID;
        if (!ParseFolderName(folder, subwagon, wagonID)) {
            std::cerr << "Error: " << folder << " has no wagon ID (_id<number>), so its species is unknown.\n";
            ok = false;
            continue;
        }
        if (!names.species.count(wagonID) || !names.configTag.count(subwagon)) {
            std::cerr << "Error: " << folder << ": " << (names.species.count(wagonID) ? "subwagon " + subwagon : "wagon ID " + wagonID)
                      << " is not in " << namesPath << "\n";
            ok = false;
            continue;
        }
        const std::string species = names.species[wagonID];
        const std::string outputName = "ConsumerResults_" + species + names.configTag[subwagon] + ".root";
        if (!outputNames.insert(outputName).second) {
            std::cerr << "Error: " << folder << " and another folder would both become " << outputName << "\n";
            ok = false;
            continue;
        }
        jobs.push_back({folder, wagonID, species, outputName});
    }
    if (jobs.empty()) {
        std::cerr << "Error: nothing to split in " << mergedPath << "\n";
        return 1;
    }

    // ---- 2. The species of each wagon ID, against the sign of the Armenteros alpha ----
    std::map<std::string, bool> checked; // Wagon ID -> at least one plot confirmed it
    for (const SplitJob& job : jobs) {
        checked[job.wagonID]; // false until confirmed
        const double expectedSign = (job.species == "JustLambda") ? 1. : (job.species == "JustAntiLambda") ? -1. : 0.;
        std::unique_ptr<TH2> armenteros(merged->Get<TH2>((job.folder + "/" + kArmenterosPlot).c_str()));
        if (!armenteros || armenteros->GetEntries() == 0 || expectedSign == 0.) continue;
        const double meanAlpha = armenteros->GetMean(1);
        const bool agrees = meanAlpha * expectedSign > 0.;
        std::cout << "  Species check: ID " << job.wagonID << " is " << job.species << ", <Armenteros alpha> = " << meanAlpha
                  << (agrees ? "  -> OK" : "  -> WRONG SPECIES") << "\n";
        if (!agrees) {
            std::cerr << "Error: the data of wagon ID " << job.wagonID << " are not " << job.species << ". Correct " << namesPath << "\n";
            ok = false;
        }
        checked[job.wagonID] = agrees;
    }
    if (!ok) {
        std::cerr << "Nothing was written.\n";
        return 1;
    }
    for (const auto& [wagonID, isChecked] : checked)
        if (!isChecked) std::cout << "  [Warning] No Armenteros plot for ID " << wagonID << ": its species was not checked against the data.\n";

    // ---- 3. Split ----
    const std::string stageDir = outputDir + "/.split_stage";
    gSystem->mkdir(stageDir.c_str(), kTRUE);
    for (const SplitJob& job : jobs) {
        const std::string stagePath = stageDir + "/" + job.outputName;
        std::unique_ptr<TFile> out(TFile::Open(stagePath.c_str(), "RECREATE", "", merged->GetCompressionSettings()));
        if (!out || out->IsZombie()) {
            std::cerr << "Error: could not create " << stagePath << "\n";
            return 1;
        }
        const int nObjects = CopyFolder(merged->GetDirectory(job.folder.c_str()), out->mkdir(kTaskDir.c_str()));
        out->Close();
        if (nObjects <= 0 || out->TestBit(TFile::kWriteError)) { // The write error: a full disk
            std::cerr << "Error: could not write " << stagePath << " (" << nObjects << " objects)\n";
            return 1;
        }
        std::cout << "  " << job.folder << "  ->  " << job.outputName << "  (" << nObjects << " objects)\n";
    }
    for (const SplitJob& job : jobs)
        if (gSystem->Rename((stageDir + "/" + job.outputName).c_str(), (outputDir + "/" + job.outputName).c_str()) != 0) {
            std::cerr << "Error: could not move " << job.outputName << " to " << outputDir << "\n";
            return 1;
        }
    gSystem->Unlink(stageDir.c_str());

    std::cout << "  Split " << jobs.size() << " folder(s) into " << outputDir << "\n";
    return 0;
}
