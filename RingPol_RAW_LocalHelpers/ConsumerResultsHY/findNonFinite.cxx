/*
* ============================================================
* findNonFinite.cxx
* Lists every histogram, profile and THnSparse that holds a NaN or an infinity, bins outside the axes included. A single
* candidate filled with a NaN is enough to make its bin NaN, and hadd then carries it into the merged file: the entries
* look right, but the mean is NaN, and a 2D map with one such bin is drawn empty.
*
* Prints one line per object, separated by tabs: file, object, number of bad bins, position of the first one.
*
* Usage: ./findNonFinite.exe <file.root> [<file.root> ...]
* (find_nonfinite.sh compiles it, and runs it on a wagon folder)
* ============================================================
*/

#include <cmath>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "TArrayD.h"
#include "TArrayF.h"
#include "TClass.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "THnBase.h"
#include "TKey.h"
#include "TString.h"

/// @brief One coordinate of a bin: its center, or on which side of the axis it falls.
std::string BinPosition(const TAxis* axis, int bin) {
    if (bin < 1) return "underflow";
    if (bin > axis->GetNbins()) return "overflow";
    return Form("%.4g", axis->GetBinCenter(bin));
}

/// @brief The bad bins of a histogram or profile. For a profile the array holds the sum of y, not its mean.
long CountBadBins(TH1* h, std::string& firstPosition) {
    const TArrayD* arrayD = dynamic_cast<const TArrayD*>(h);
    const TArrayF* arrayF = dynamic_cast<const TArrayF*>(h);
    const TArrayD* sumw2 = h->GetSumw2();
    long nBad = 0;
    for (int bin = 0; bin < h->GetNcells(); ++bin) {
        const double content = arrayD ? arrayD->GetArray()[bin] : arrayF ? arrayF->GetArray()[bin] : 0.; // Integers cannot be NaN
        const double error2 = (bin < sumw2->GetSize()) ? sumw2->GetArray()[bin] : 0.;
        if (std::isfinite(content) && std::isfinite(error2)) continue;
        if (nBad++ > 0) continue;
        int x = 0, y = 0, z = 0;
        h->GetBinXYZ(bin, x, y, z);
        firstPosition = "x: " + BinPosition(h->GetXaxis(), x);
        if (h->GetDimension() > 1) firstPosition += ", y: " + BinPosition(h->GetYaxis(), y);
        if (h->GetDimension() > 2) firstPosition += ", z: " + BinPosition(h->GetZaxis(), z);
    }
    return nBad;
}

long CountBadBins(THnBase* h, std::string& firstPosition) {
    long nBad = 0;
    std::vector<int> coordinates(h->GetNdimensions());
    for (Long64_t bin = 0; bin < h->GetNbins(); ++bin) {
        if (std::isfinite(h->GetBinContent(bin, coordinates.data())) && std::isfinite(h->GetBinError2(bin))) continue;
        if (nBad++ > 0) continue;
        for (int axis = 0; axis < h->GetNdimensions(); ++axis)
            firstPosition += (axis ? ", " : "") + BinPosition(h->GetAxis(axis), coordinates[axis]);
    }
    return nBad;
}

void ScanFolder(TDirectory* folder, const std::string& path, const std::string& fileName) {
    std::set<std::string> done; // The keys of one name are its versions, the newest first: only that one counts
    for (TObject* entry : *folder->GetListOfKeys()) {
        TKey* key = static_cast<TKey*>(entry);
        if (!done.insert(key->GetName()).second) continue;
        const std::string name = path + key->GetName();
        const TClass* type = TClass::GetClass(key->GetClassName());
        if (type->InheritsFrom(TDirectory::Class())) {
            ScanFolder(folder->GetDirectory(key->GetName()), name + "/", fileName);
            continue;
        }
        const bool isHist = type->InheritsFrom(TH1::Class());
        if (!isHist && !type->InheritsFrom(THnBase::Class())) continue;
        std::unique_ptr<TObject> object(key->ReadObj());
        std::string firstPosition;
        const long nBad = isHist ? CountBadBins(static_cast<TH1*>(object.get()), firstPosition)
                                 : CountBadBins(static_cast<THnBase*>(object.get()), firstPosition);
        if (nBad > 0) std::cout << fileName << "\t" << name << "\t" << nBad << "\t" << firstPosition << "\n";
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <file.root> [<file.root> ...]\n";
        return 1;
    }
    TH1::AddDirectory(kFALSE); // The objects read here are deleted here
    int exitCode = 0;
    for (int i = 1; i < argc; ++i) {
        std::unique_ptr<TFile> file(TFile::Open(argv[i], "READ"));
        if (!file || file->IsZombie()) {
            std::cerr << "Error: could not open " << argv[i] << "\n";
            exitCode = 1;
            continue;
        }
        const std::string path = argv[i];
        ScanFolder(file.get(), "", path.substr(path.find_last_of('/') + 1));
    }
    return exitCode;
}
