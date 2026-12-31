/*
* ============================================================
* makeSyntheticConsumer.cxx
* Writes files that look like the output of the derived-data consumer (ConsumerResults_*.root), filled with random numbers.
* The closure tests run the post-processing on them, so they need neither real data nor the O2 consumer.
*
* What a file holds is not written in this code: it is read from a layout, a text file with every histogram, profile and
* THnSparse of a real output, and their axes (consumer_layout.txt). When the consumer books something new, write the layout
* again from a new file:
*
*   ./makeSyntheticConsumer.exe --describe consumer_layout.txt ConsumerResults_JustLambda.root \
*                               useRingZ=ConsumerResults_JustLambda_useRingZ.root \
*                               analysisCuts=ConsumerResults_JustLambda_analysisCuts.root
*
*   The first file gives the objects that every configuration has. Each <tag>=<file> adds those that only that file has:
*   they are written only in outputs with <tag> in their name.
*
* To write one consumer output (same arguments, same file, always):
*
*   ./makeSyntheticConsumer.exe consumer_layout.txt <output.root> <seed> <statistics> <ring>
*
*   statistics : how much to fill, 1 being a few thousand entries per histogram
*   ring       : the mean of the ring observable
*
* And small AO2Ds with the four trees that zvtxBitForensics reads:
*
*   ./makeSyntheticConsumer.exe --ao2d <output.root> <seed> <collisions per dataframe>
*
* The numbers have the shapes that the macros look for (a mass peak, a sine in phi, positive denominators), and nothing
* else: each histogram is filled on its own, so two of them do not describe the same candidates. The macros that check
* one histogram against another will complain about it in their logs. That is expected.
* ============================================================
*/

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "TAxis.h"
#include "TClass.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TH2F.h"
#include "TH3D.h"
#include "TH3F.h"
#include "THnSparse.h"
#include "TKey.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TProfile3D.h"
#include "TRandom3.h"
#include "TTree.h"

// ------------------------------------------------------------
// The layout
// ------------------------------------------------------------

/// @brief The bins of an axis. Many histograms share the same ones, so the layout lists each set of bins only once.
struct Binning {
    std::vector<double> edges;
    bool uniform = false;            // Written as "n low high", which is shorter, and gives back the same edges
    std::vector<std::string> labels; // Empty when no bin has a label
    bool operator<(const Binning& other) const { return std::tie(edges, uniform, labels) < std::tie(other.edges, other.uniform, other.labels); }
};

struct LayoutAxis {
    std::string binning; // Its name in the layout
    std::string name, title;
};

/// @brief One histogram, profile or THnSparse of the consumer output.
struct LayoutObject {
    std::string path, className, title;
    std::string tag; // "-": in every output. Otherwise: only in the outputs with this tag in their name
    std::vector<LayoutAxis> axes;
};

struct Layout {
    std::map<std::string, Binning> binnings;
    std::vector<LayoutObject> objects;
};

std::vector<std::string> SplitTabs(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream in(line);
    for (std::string field; std::getline(in, field, '\t');) fields.push_back(field);
    if (!line.empty() && line.back() == '\t') fields.push_back("");
    return fields;
}

/// @brief Reads a layout. The format is described in the header that WriteLayout writes.
bool ReadLayout(const std::string& fileName, Layout& layout) {
    std::ifstream in(fileName);
    if (!in) {
        std::cerr << "Error: cannot open the layout " << fileName << "\n";
        return false;
    }
    int lineNumber = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNumber;
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> fields = SplitTabs(line);
        if (fields[0] == "bins" && fields.size() == 4) {
            Binning& binning = layout.binnings[fields[1]];
            binning.uniform = (fields[2] == "uniform");
            std::stringstream values(fields[3]);
            for (double value; values >> value;) binning.edges.push_back(value);
            if (binning.uniform) {
                const int n = static_cast<int>(binning.edges.at(0));
                const TAxis axis(n, binning.edges.at(1), binning.edges.at(2));
                binning.edges.clear();
                for (int bin = 1; bin <= n + 1; ++bin) binning.edges.push_back(axis.GetBinLowEdge(bin));
            }
        } else if (fields[0] == "labels" && fields.size() >= 3) {
            layout.binnings[fields[1]].labels.assign(fields.begin() + 2, fields.end());
        } else if (fields[0] == "object" && fields.size() >= 8 && (fields.size() - 5) % 3 == 0) {
            LayoutObject object{fields[1], fields[2], fields[4], fields[3], {}};
            for (size_t i = 5; i < fields.size(); i += 3) object.axes.push_back({fields[i], fields[i + 1], fields[i + 2]});
            for (const LayoutAxis& axis : object.axes)
                if (!layout.binnings.count(axis.binning)) {
                    std::cerr << "Error: " << fileName << ", line " << lineNumber << ": unknown bins " << axis.binning << "\n";
                    return false;
                }
            layout.objects.push_back(object);
        } else {
            std::cerr << "Error: " << fileName << ", line " << lineNumber << " is not a line of a layout: " << line.substr(0, 80) << "\n";
            return false;
        }
    }
    return true;
}

// ------------------------------------------------------------
// --describe: from a real output to a layout
// ------------------------------------------------------------

/// @brief Collects the layout of the objects below a folder. Binnings get their names here, in order of appearance.
struct Describer {
    std::map<Binning, std::string> names;
    std::vector<std::pair<std::string, Binning>> binnings; // In order of appearance
    std::vector<LayoutObject> objects;
    std::set<std::string> known; // Paths already described
    int nSkipped = 0;

    std::string NameOf(const TAxis* axis) {
        Binning binning;
        binning.uniform = !axis->IsVariableBinSize();
        for (int bin = 1; bin <= axis->GetNbins() + 1; ++bin) binning.edges.push_back(axis->GetBinLowEdge(bin));
        bool hasLabels = false;
        for (int bin = 1; bin <= axis->GetNbins(); ++bin) {
            binning.labels.push_back(axis->GetBinLabel(bin));
            hasLabels |= !binning.labels.back().empty();
        }
        if (!hasLabels) binning.labels.clear();
        const auto [it, isNew] = names.emplace(binning, "B" + std::to_string(names.size() + 1));
        if (isNew) binnings.push_back({it->second, binning});
        return it->second;
    }

    void Walk(TDirectory* folder, const std::string& prefix, const std::string& tag) {
        std::set<std::string> seen; // The newest cycle of a key comes first
        for (TObject* entry : *folder->GetListOfKeys()) {
            TKey* key = static_cast<TKey*>(entry);
            const std::string path = prefix + key->GetName();
            if (!seen.insert(key->GetName()).second) continue;
            const TClass* objectClass = TClass::GetClass(key->GetClassName());
            if (objectClass && objectClass->InheritsFrom(TDirectory::Class())) {
                Walk(folder->GetDirectory(key->GetName()), path + "/", tag);
                continue;
            }
            if (known.count(path)) continue;
            LayoutObject object{path, key->GetClassName(), "", tag, {}};
            std::unique_ptr<TObject> read(key->ReadObj());
            std::vector<const TAxis*> axes;
            if (const TH1* h = dynamic_cast<const TH1*>(read.get())) {
                axes = {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()};
                axes.resize(h->GetDimension());
            } else if (const THnBase* hn = dynamic_cast<const THnBase*>(read.get())) {
                for (int i = 0; i < hn->GetNdimensions(); ++i) axes.push_back(hn->GetAxis(i));
            } else {
                std::cerr << "Skipped, neither a histogram nor a THnSparse: " << path << " (" << key->GetClassName() << ")\n";
                ++nSkipped;
                continue;
            }
            object.title = read->GetTitle();
            for (const TAxis* axis : axes) object.axes.push_back({NameOf(axis), axis->GetName(), axis->GetTitle()});
            // The value axis of a histogram or profile (nothing uses its bins) can have a title too: kept as a last axis, with bins "-"
            if (const TH1* h = dynamic_cast<const TH1*>(read.get())) {
                const TAxis* value = h->GetDimension() == 1 ? h->GetYaxis() : h->GetDimension() == 2 ? h->GetZaxis() : nullptr;
                if (value && value->GetTitle()[0] != '\0') object.title += std::string("\\value ") + value->GetTitle();
            }
            known.insert(path);
            objects.push_back(object);
        }
    }

    bool Write(const std::string& fileName, const std::vector<std::string>& sources) const {
        std::ofstream out(fileName);
        out.precision(17);
        out << "# Layout of the derived-data consumer's output, written by makeSyntheticConsumer.exe --describe from:\n";
        for (const std::string& source : sources) out << "#   " << source << "\n";
        out << "# Fields are separated by tabs:\n"
               "#   bins     <name>  uniform   <n low high>\n"
               "#   bins     <name>  variable  <edges>\n"
               "#   labels   <name>  <label of bin 1>  <label of bin 2> ...\n"
               "#   object   <path>  <class>  <tag, or - for every output>  <title>  then, per axis: <bins>  <name>  <title>\n"
               "# In a title, what follows \\value is the title of the axis of the values.\n";
        for (const auto& [name, binning] : binnings) {
            out << "bins\t" << name << "\t" << (binning.uniform ? "uniform" : "variable") << "\t";
            if (binning.uniform) out << binning.edges.size() - 1 << " " << binning.edges.front() << " " << binning.edges.back();
            else for (size_t i = 0; i < binning.edges.size(); ++i) out << (i ? " " : "") << binning.edges[i];
            out << "\n";
            if (binning.labels.empty()) continue;
            out << "labels\t" << name;
            for (const std::string& label : binning.labels) out << "\t" << label;
            out << "\n";
        }
        for (const LayoutObject& object : objects) {
            out << "object\t" << object.path << "\t" << object.className << "\t" << object.tag << "\t" << object.title;
            for (const LayoutAxis& axis : object.axes) out << "\t" << axis.binning << "\t" << axis.name << "\t" << axis.title;
            out << "\n";
        }
        return static_cast<bool>(out);
    }
};

int Describe(const std::string& layoutName, const std::vector<std::string>& inputs) {
    Describer describer;
    for (size_t i = 0; i < inputs.size(); ++i) {
        const size_t equal = inputs[i].find('=');
        if ((i == 0) != (equal == std::string::npos)) {
            std::cerr << "Error: the first file has no tag, and every other is written as <tag>=<file>\n";
            return 1;
        }
        const std::string tag = i == 0 ? "-" : inputs[i].substr(0, equal), fileName = i == 0 ? inputs[i] : inputs[i].substr(equal + 1);
        const std::unique_ptr<TFile> file(TFile::Open(fileName.c_str(), "READ"));
        if (!file || file->IsZombie()) return 1;
        const size_t nBefore = describer.objects.size();
        describer.Walk(file.get(), "", tag);
        std::cout << "  " << describer.objects.size() - nBefore << " objects from " << fileName << (i ? " that the previous files do not have\n" : "\n");
    }
    if (!describer.Write(layoutName, inputs)) return 1;
    std::cout << "Wrote " << layoutName << ": " << describer.objects.size() << " objects, " << describer.binnings.size() << " different axes, "
              << describer.nSkipped << " skipped\n";
    return 0;
}

// ------------------------------------------------------------
// The numbers
// ------------------------------------------------------------

/// @brief A seed for each object, from its path: adding an object to the layout does not change the others. (FNV-1a. Not
///        std::hash, whose values depend on the compiler)
UInt_t SeedOf(const std::string& path, UInt_t seed) {
    UInt_t hash = 2166136261u;
    for (const char c : path + "#" + std::to_string(seed)) hash = (hash ^ static_cast<unsigned char>(c)) * 16777619u;
    return hash ? hash : 1; // For TRandom3, 0 means "a different seed every time"
}

/// @brief Fills one object. What each one gets is decided by its axes and its name, see the comments below.
class Filler {
public:
    Filler(const std::string& path, UInt_t seed, double howMuch, double meanRing)
        : rng(SeedOf(path, seed)), name(path.substr(path.rfind('/') + 1)), statistics(howMuch), ring(meanRing) {
        auto has = [this](const char* text) { return name.find(text) != std::string::npos; };
        isDenominator = has("Den") || has("NzSq") || has("CosSq");
        isNumerator = has("KappaNum");
    }

    /// @brief Histograms and profiles: entries that grow with the number of cells, up to a limit.
    void Fill(TH1* h) {
        double nFills = std::min(40000., 3000. + 20. * h->GetNcells()) * statistics;
        if (name.find("p3dRingObservableVsPhiAEEVsProxyEtaVsMassRegion") == 0) nFills *= 25; // Its slices are fitted: no empty bins
        for (long i = 0; i < nFills; ++i) {
            const double x = Coordinate(h->GetXaxis()), y = Coordinate(h->GetYaxis()), z = Coordinate(h->GetZaxis());
            if (auto* p1 = dynamic_cast<TProfile*>(h)) p1->Fill(x, Value(x, h->GetXaxis()));
            else if (auto* p2 = dynamic_cast<TProfile2D*>(h)) p2->Fill(x, y, Value(x, h->GetXaxis()));
            else if (auto* p3 = dynamic_cast<TProfile3D*>(h)) p3->Fill(x, y, z, Value(x, h->GetXaxis()));
            else if (auto* h3 = dynamic_cast<TH3*>(h)) h3->Fill(x, y, z);
            else if (auto* h2 = dynamic_cast<TH2*>(h)) h2->Fill(x, y);
            else h->Fill(x);
        }
    }

    /// @brief The template's inputs: the bins of the last axis are the number of candidates, and the sums of a cosine and of
    ///        a sine over them.
    void Fill(THnSparse* h) {
        const int nAxes = h->GetNdimensions();
        std::vector<double> x(nAxes);
        for (int i = 0; i < 12000 * statistics; ++i) {
            for (int axis = 0; axis + 1 < nAxes; ++axis) x[axis] = Coordinate(h->GetAxis(axis));
            const double cosine = rng.Gaus(ring, 0.7), sine = rng.Gaus(0., 0.7);
            x.back() = 0.;
            h->Fill(x.data());
            x.back() = 1.;
            h->Fill(x.data(), cosine);
            x.back() = 2.;
            h->Fill(x.data(), sine);
        }
    }

private:
    TRandom3 rng;
    std::string name;
    double statistics, ring;
    bool isDenominator, isNumerator;

    double Coordinate(const TAxis* axis) {
        const double low = axis->GetXmin(), high = axis->GetXmax();
        if (axis->GetNbins() == 2 && low == 0. && high == 2.) return rng.Rndm() < 0.8 ? 1.5 : 0.5;                      // OutOfPeak and InPeak
        if (low > 1.05 && high < 1.2) return rng.Rndm() < 0.6 ? rng.Gaus(1.1157, 0.0018) : rng.Uniform(low, high); // The Lambda mass
        return rng.Uniform(low, high);
    }

    /// @brief What a profile averages: the ring, with a sine in phi, or a slope in any other variable. The denominators of the
    ///        ratios are kept away from zero.
    double Value(double x, const TAxis* axis) {
        if (isDenominator) return rng.Gaus(0.5, 0.1);
        if (isNumerator) return rng.Gaus(0.15, 0.05);
        const bool isPhi = std::fabs(axis->GetXmax() - M_PI) < 0.01;
        return ring + (isPhi ? 0.3 * std::sin(x) : 0.05 * x / axis->GetXmax()) + rng.Gaus(0., 1.);
    }
};

// ------------------------------------------------------------
// Writing one consumer output
// ------------------------------------------------------------

/// @brief An empty histogram or profile of the class that the layout asks for, or nullptr if this code does not know it.
std::unique_ptr<TH1> BookHistogram(const std::string& className, const std::string& name, const std::vector<const Binning*>& b) {
    const char* n = name.c_str();
    auto bins = [&b](size_t axis) { return static_cast<int>(b[axis]->edges.size()) - 1; };
    auto edges = [&b](size_t axis) { return b[axis]->edges.data(); };
    TH1* h = nullptr;
    if (b.size() == 1) {
        if (className == "TH1D") h = new TH1D(n, "", bins(0), edges(0));
        else if (className == "TH1F") h = new TH1F(n, "", bins(0), edges(0));
        else if (className == "TH1I") h = new TH1I(n, "", bins(0), edges(0));
        else if (className == "TProfile") h = new TProfile(n, "", bins(0), edges(0));
    } else if (b.size() == 2) {
        if (className == "TH2D") h = new TH2D(n, "", bins(0), edges(0), bins(1), edges(1));
        else if (className == "TH2F") h = new TH2F(n, "", bins(0), edges(0), bins(1), edges(1));
        else if (className == "TProfile2D") h = new TProfile2D(n, "", bins(0), edges(0), bins(1), edges(1));
    } else if (b.size() == 3) {
        if (className == "TH3D") h = new TH3D(n, "", bins(0), edges(0), bins(1), edges(1), bins(2), edges(2));
        else if (className == "TH3F") h = new TH3F(n, "", bins(0), edges(0), bins(1), edges(1), bins(2), edges(2));
        else if (className == "TProfile3D") h = new TProfile3D(n, "", bins(0), edges(0), bins(1), edges(1), bins(2), edges(2));
    }
    return std::unique_ptr<TH1>(h);
}

/// @brief The bins of an axis as the consumer books them (uniform ones stay uniform), its labels and its titles.
void SetAxis(TAxis* axis, const Binning& binning, const LayoutAxis& description) {
    if (binning.uniform) axis->Set(static_cast<int>(binning.edges.size()) - 1, binning.edges.front(), binning.edges.back());
    for (size_t i = 0; i < binning.labels.size(); ++i)
        if (!binning.labels[i].empty()) axis->SetBinLabel(static_cast<int>(i) + 1, binning.labels[i].c_str());
    axis->SetName(description.name.c_str());
    axis->SetTitle(description.title.c_str());
}

int WriteConsumer(const std::string& layoutName, const std::string& outputName, UInt_t seed, double statistics, double ring) {
    Layout layout;
    if (!ReadLayout(layoutName, layout)) return 1;
    const std::string baseName = outputName.substr(outputName.rfind('/') + 1);
    TFile file(outputName.c_str(), "RECREATE");
    if (file.IsZombie()) return 1;
    int nWritten = 0, nUnknown = 0;
    for (const LayoutObject& object : layout.objects) {
        if (object.tag != "-" && baseName.find(object.tag) == std::string::npos) continue;
        const size_t slash = object.path.rfind('/');
        const std::string folder = slash == std::string::npos ? "" : object.path.substr(0, slash), name = object.path.substr(slash + 1);
        if (!folder.empty() && !file.GetDirectory(folder.c_str())) file.mkdir(folder.c_str());
        file.cd(folder.c_str());

        std::vector<const Binning*> binnings;
        for (const LayoutAxis& axis : object.axes) binnings.push_back(&layout.binnings.at(axis.binning));
        const size_t valueTitle = object.title.find("\\value ");
        const std::string title = object.title.substr(0, valueTitle);
        Filler filler(object.path, seed, statistics, ring);

        if (object.className == "THnSparseT<TArrayD>" || object.className == "THnSparseT<TArrayF>") {
            std::vector<int> nBins;
            std::vector<double> low, high;
            for (const Binning* binning : binnings) {
                nBins.push_back(static_cast<int>(binning->edges.size()) - 1);
                low.push_back(binning->edges.front());
                high.push_back(binning->edges.back());
            }
            std::unique_ptr<THnSparse> h;
            if (object.className == "THnSparseT<TArrayD>") h = std::make_unique<THnSparseD>(name.c_str(), title.c_str(), nBins.size(), nBins.data(), low.data(), high.data());
            else h = std::make_unique<THnSparseF>(name.c_str(), title.c_str(), nBins.size(), nBins.data(), low.data(), high.data());
            h->Sumw2();
            for (size_t i = 0; i < binnings.size(); ++i) {
                if (!binnings[i]->uniform) h->GetAxis(i)->Set(nBins[i], binnings[i]->edges.data());
                SetAxis(h->GetAxis(i), *binnings[i], object.axes[i]);
            }
            filler.Fill(h.get());
            h->Write();
        } else if (const std::unique_ptr<TH1> h = BookHistogram(object.className, name, binnings)) {
            h->SetTitle(title.c_str());
            TAxis* axes[3] = {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()};
            for (size_t i = 0; i < binnings.size(); ++i) SetAxis(axes[i], *binnings[i], object.axes[i]);
            if (valueTitle != std::string::npos) axes[binnings.size()]->SetTitle(object.title.substr(valueTitle + 7).c_str());
            filler.Fill(h.get());
            h->Write();
        } else {
            if (nUnknown++ < 5) std::cerr << "Error: this code cannot book a " << object.className << " with " << binnings.size() << " axes: " << object.path << "\n";
            continue;
        }
        ++nWritten;
    }
    file.Close();
    std::cout << "Wrote " << outputName << ": " << nWritten << " objects\n";
    return nUnknown ? 1 : 0;
}

// ------------------------------------------------------------
// --ao2d: the trees that zvtxBitForensics reads
// ------------------------------------------------------------

/// @brief Drops the last bits of a float, as the derived data do to compress better: what the forensics look for.
float Truncated(double value, int bitsKept) {
    int exponent = 0;
    const double mantissa = std::frexp(value, &exponent), scale = std::ldexp(1., bitsKept);
    return static_cast<float>(std::ldexp(std::round(mantissa * scale) / scale, exponent));
}

int WriteAO2D(const std::string& outputName, UInt_t seed, int nCollisions) {
    TRandom3 rng(SeedOf("AO2D", seed));
    TFile file(outputName.c_str(), "RECREATE");
    if (file.IsZombie()) return 1;
    for (int dataframe = 0; dataframe < 2; ++dataframe) {
        file.mkdir(Form("DF_%u%d", 1000 + seed, dataframe))->cd();
        float zvtx = 0.f, centFT0M = 0.f, centFT0C = 0.f, centFV0A = 0.f, rate = 0.f, jetPt = 0.f, leadPt = 0.f;
        int collisionOfJet = 0, collisionOfLead = 0, collisionOfV0 = 0;
        TTree collisions("O2ringcollision", "O2ringcollision"), jets("O2ringjet", "O2ringjet"), leads("O2ringleadp", "O2ringleadp"), v0s("O2ringlav0", "O2ringlav0");
        collisions.Branch("fZvtx", &zvtx);
        collisions.Branch("fCentFT0M", &centFT0M);
        collisions.Branch("fCentFT0C", &centFT0C);
        collisions.Branch("fCentFV0A", &centFV0A);
        collisions.Branch("fInteractionRate", &rate);
        jets.Branch("fIndexRingCollisions", &collisionOfJet);
        jets.Branch("fJetPt", &jetPt);
        leads.Branch("fIndexRingCollisions", &collisionOfLead);
        leads.Branch("fLeadParticlePt", &leadPt);
        v0s.Branch("fIndexRingCollisions", &collisionOfV0);
        for (int collision = 0; collision < nCollisions; ++collision) {
            if (collision % 200 != 1) zvtx = Truncated(rng.Gaus(0., 5.), 16); // Every now and then, the same as the previous one
            centFT0M = Truncated(rng.Uniform(0., 100.), 12);
            centFT0C = Truncated(rng.Uniform(0., 100.), 12);
            centFV0A = Truncated(rng.Uniform(0., 100.), 12);
            rate = Truncated(rng.Uniform(1.e4, 5.e5), 10);
            collisions.Fill();
            collisionOfJet = collisionOfLead = collisionOfV0 = collision;
            for (int i = rng.Poisson(0.7); i > 0; --i) {
                jetPt = Truncated(8. + rng.Exp(6.), 14);
                jets.Fill();
            }
            if (rng.Rndm() < 0.9) {
                leadPt = Truncated(2. + rng.Exp(2.), 14);
                leads.Fill();
            }
            for (int i = 1 + rng.Poisson(0.2); i > 0; --i) v0s.Fill();
        }
        collisions.Write();
        jets.Write();
        leads.Write();
        v0s.Write();
    }
    file.Close();
    std::cout << "Wrote " << outputName << "\n";
    return 0;
}

int main(int argc, char** argv) {
    TH1::AddDirectory(false); // Each object belongs to the code that books it, not to the file
    const std::vector<std::string> args(argv + 1, argv + argc);
    if (args.size() >= 3 && args[0] == "--describe") return Describe(args[1], {args.begin() + 2, args.end()});
    if (args.size() == 4 && args[0] == "--ao2d") return WriteAO2D(args[1], std::stoul(args[2]), std::stoi(args[3]));
    if (args.size() == 5 && args[0][0] != '-') return WriteConsumer(args[0], args[1], std::stoul(args[2]), std::stod(args[3]), std::stod(args[4]));
    std::cerr << "Usage: " << argv[0] << " <layout.txt> <output.root> <seed> <statistics> <ring>\n"
              << "       " << argv[0] << " --describe <layout.txt> <ConsumerResults.root> [<tag>=<ConsumerResults_tag.root> ...]\n"
              << "       " << argv[0] << " --ao2d <output.root> <seed> <collisions per dataframe>\n";
    return 1;
}
