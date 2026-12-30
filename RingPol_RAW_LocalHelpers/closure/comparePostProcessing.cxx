/*
* ============================================================
* comparePostProcessing.cxx
* Closure test of the post-processing: are two sets of output files (canvases, histograms, graphs) the same?
* Not to be confused with O2PhysicsTools/compareConsumerOutputs.cxx, which compares the outputs of the O2 consumer itself.
*
* Usage:
*   ./comparePostProcessing.exe <before> <after> [options]
*
*   <before>, <after> : two .root files, or two folders. In a folder, every .root file below it counts, except the symbolic
*                       links: run_closure.sh links the inputs, and only the outputs are of interest.
*   --map <file>      : what moved, was removed or is new, when that is intended (see below)
*   --tolerance <t>   : accept numbers that differ by less than t, relative to the largest number of the same list (default: 0)
*   --report <file>   : write every difference there. The terminal only gets the first ones
*   --strict          : internal names count as differences (see "same drawing" below)
*
* Every object falls into one of these:
*   identical        : the same bytes in both files, so the same numbers, titles, colours, pads...
*   same drawing     : the bytes differ, but only in what a plot does not show: the names of the objects inside a canvas
*                      (often made unique with a counter), or the list of colours that ROOT sometimes stores with it
*   within tolerance : the numbers differ by less than --tolerance, and nothing else differs
*   DIFFERENT        : anything else. The report says where: which object of the canvas, which bin, which title
*   MISSING, NEW     : only before, or only after
*
* Exit code: 0 if there is nothing in the last three, 1 if there is, 2 if the comparison could not be made.
*
* The map has one "<old> <new>" pair per line, and "#" starts a comment. An address is <file>:<path in the file>, or only the
* path when two files are compared. One that ends in "/" or ":" stands for everything below it, and one that starts with the
* two characters of "any folder", an asterisk and a slash, for the same address in every wagon:
*
*   PP/Synthetic/results_consumer/auxiliarySummaryPlots.root:EQD/   PP/Synthetic/results_consumer/story.root:EQD/   # Moved
*   PP/Synthetic/results_consumer/auxiliarySummaryPlots.root:Old/   -                                              # Removed
*   -   PP/Synthetic/results_consumer/auxiliarySummaryPlots.root:Extra/                                            # New
*
* (README.md has these examples for every wagon. Here, that asterisk and slash would end this comment)
*
* Two runs of the same code must give "identical" for everything. If they do not, something in it is random.
* ============================================================
*/

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

#include "RZip.h"
#include "TBufferJSON.h"
#include "TClass.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TKey.h"
#include "TROOT.h"
#include "TString.h"

constexpr size_t kMaxPrinted = 8;           // Objects of each kind on the terminal. The report has all of them
constexpr size_t kMaxFindingsPerObject = 4; // Differences printed for one object, of the many that a changed curve gives

// ------------------------------------------------------------
// Input: every object of the files, with a hash of its bytes
// ------------------------------------------------------------

struct StoredObject {
    std::string file; // Where to read it again, if it has to be compared in detail
    std::string path;
    int cycle = 0;
    std::string className;
    size_t hash = 0;
    int length = 0;
    bool hasColours = false; // ROOT stored its list of colours with it (see IsColourList)
};
using ObjectMap = std::map<std::string, StoredObject>; // Address -> object

/// @brief The uncompressed bytes of an object, as they are in the file. Reading the object and writing it again would not do:
///        ROOT adds its current list of colours to a canvas when it writes one.
std::vector<char> StoredBytes(TFile& file, const TKey* key) {
    const int nBytes = key->GetNbytes(), keyLength = key->GetKeylen(), objectLength = key->GetObjlen();
    std::vector<char> record(nBytes), object(objectLength);
    file.Seek(key->GetSeekKey());
    if (file.ReadBuffer(record.data(), nBytes)) return {};
    if (objectLength <= nBytes - keyLength) { // Not compressed
        std::memcpy(object.data(), record.data() + keyLength, objectLength);
        return object;
    }
    unsigned char* source = reinterpret_cast<unsigned char*>(record.data()) + keyLength;
    for (int done = 0; done < objectLength;) { // Compressed in blocks of up to 16 MB
        int blockIn = 0, blockOut = 0, unzipped = 0;
        if (R__unzip_header(&blockIn, source, &blockOut) != 0) return {};
        R__unzip(&blockIn, source, &blockOut, reinterpret_cast<unsigned char*>(object.data()) + done, &unzipped);
        if (unzipped == 0) return {};
        done += unzipped;
        source += blockIn;
    }
    return object;
}

void CollectObjects(TFile& file, TDirectory* folder, const std::string& prefix, const std::string& addressPrefix, ObjectMap& objects) {
    std::set<std::string> seen; // The newest cycle of a key comes first, and has the plain address
    for (TObject* entry : *folder->GetListOfKeys()) {
        const TKey* key = static_cast<TKey*>(entry);
        const std::string path = prefix + key->GetName();
        const bool isNewest = seen.insert(key->GetName()).second;
        const TClass* objectClass = TClass::GetClass(key->GetClassName());
        if (objectClass && objectClass->InheritsFrom(TDirectory::Class())) {
            if (isNewest) CollectObjects(file, folder->GetDirectory(key->GetName()), path + "/", addressPrefix, objects);
            continue;
        }
        const std::vector<char> bytes = StoredBytes(file, key);
        const std::string address = addressPrefix + path + (isNewest ? "" : ";" + std::to_string(key->GetCycle()));
        const std::string_view view(bytes.data(), bytes.size());
        objects[address] = {file.GetName(), path, key->GetCycle(), key->GetClassName(), std::hash<std::string_view>{}(view), key->GetObjlen(),
                            view.find("ListOfColors") != std::string_view::npos};
    }
}

/// @brief The .root files of a folder (relative path -> path), or the file itself with an empty relative path.
bool FindFiles(const std::string& input, std::map<std::string, std::string>& files) {
    namespace fs = std::filesystem;
    if (fs::is_regular_file(input)) {
        files[""] = input;
        return true;
    }
    if (!fs::is_directory(input)) {
        std::cerr << "Error: neither a file nor a folder: " << input << "\n";
        return false;
    }
    for (const fs::directory_entry& entry : fs::recursive_directory_iterator(input))
        if (entry.path().extension() == ".root" && !entry.is_symlink() && entry.is_regular_file())
            files[fs::relative(entry.path(), input).string()] = entry.path().string();
    if (files.empty()) std::cerr << "Error: no .root file in " << input << "\n";
    return !files.empty();
}

/// @brief Reads both sides, one thread per file.
bool ReadAll(const std::map<std::string, std::string> (&files)[2], ObjectMap (&objects)[2]) {
    struct Job { int side; std::string prefix, fileName; };
    std::vector<Job> jobs;
    for (int side : {0, 1})
        for (const auto& [relative, fileName] : files[side]) jobs.push_back({side, relative.empty() ? "" : relative + ":", fileName});
    std::atomic<size_t> next{0};
    std::atomic<bool> ok{true};
    std::mutex mutex;
    auto work = [&]() {
        for (size_t i = next++; i < jobs.size(); i = next++) {
            ObjectMap found;
            const std::unique_ptr<TFile> file(TFile::Open(jobs[i].fileName.c_str(), "READ"));
            const bool isGood = file && !file->IsZombie() && !file->TestBit(TFile::kRecovered); // Recovered: it was not closed properly
            if (isGood) CollectObjects(*file, file.get(), "", jobs[i].prefix, found);
            const std::lock_guard<std::mutex> lock(mutex);
            if (!isGood) {
                std::cerr << "Error: cannot read " << jobs[i].fileName << ", or it was not closed properly\n";
                ok = false;
            }
            objects[jobs[i].side].merge(found);
        }
    };
    std::vector<std::thread> threads;
    for (unsigned i = 0; i < std::min<size_t>(jobs.size(), std::clamp(std::thread::hardware_concurrency(), 1u, 8u)); ++i) threads.emplace_back(work);
    for (std::thread& thread : threads) thread.join();
    return ok;
}

// ------------------------------------------------------------
// The map of intended changes
// ------------------------------------------------------------

struct MapRule { std::string from, to; int nUsed = 0; };

const std::string ANY_FOLDER = "*/"; // At the start of an address

bool IsFolder(const std::string& pattern) { return pattern.back() == '/' || pattern.back() == ':'; }
bool IsAnywhere(const std::string& pattern) { return pattern.compare(0, ANY_FOLDER.size(), ANY_FOLDER) == 0; }

bool ReadMap(const std::string& fileName, std::vector<MapRule>& rules) {
    std::ifstream in(fileName);
    if (!in) {
        std::cerr << "Error: cannot open the map " << fileName << "\n";
        return false;
    }
    int lineNumber = 0;
    bool ok = true;
    for (std::string line; std::getline(in, line);) {
        ++lineNumber;
        std::stringstream fields(line.substr(0, line.find('#')));
        MapRule rule;
        std::string extra;
        if (!(fields >> rule.from)) continue;
        if (!(fields >> rule.to) || (fields >> extra) || (rule.from == "-" && rule.to == "-") ||
            (rule.from != "-" && rule.to != "-" && (IsFolder(rule.from) != IsFolder(rule.to) || IsAnywhere(rule.from) != IsAnywhere(rule.to)))) {
            std::cerr << "Error: " << fileName << ", line " << lineNumber << " is not \"<old> <new>\", of the same kind (objects or folders, with or without \"*/\"): " << line << "\n";
            ok = false;
            continue;
        }
        rules.push_back(rule);
    }
    return ok;
}

/// @brief Whether an address is in a pattern of the map. For one that starts with "*/", before is set to what the asterisk stands for.
bool Matches(const std::string& address, const std::string& pattern, std::string& before) {
    auto matchesAt = [&](size_t start, const std::string& rest) {
        return IsFolder(rest) ? address.compare(start, rest.size(), rest) == 0 : address.compare(start, std::string::npos, rest) == 0;
    };
    before.clear();
    if (!IsAnywhere(pattern)) return matchesAt(0, pattern);
    const std::string rest = pattern.substr(ANY_FOLDER.size());
    for (size_t start = 0; start != std::string::npos; start = address.find('/', start), start += (start != std::string::npos)) {
        if (!matchesAt(start, rest)) continue;
        before = address.substr(0, start);
        return true;
    }
    return false;
}

/// @brief The most specific rule for an address of "before", or nullptr. target is set to the address that it has in "after".
MapRule* FindRule(std::vector<MapRule>& rules, const std::string& address, std::string& target) {
    MapRule* best = nullptr;
    for (MapRule& rule : rules) {
        std::string before;
        if (rule.from == "-" || (best && rule.from.size() < best->from.size()) || !Matches(address, rule.from, before)) continue;
        best = &rule;
        if (rule.to == "-") continue;
        const size_t nSkipped = IsAnywhere(rule.from) ? ANY_FOLDER.size() : 0;
        target = before + rule.to.substr(nSkipped) + (IsFolder(rule.from) ? address.substr(before.size() + rule.from.size() - nSkipped) : "");
    }
    return best;
}

/// @brief The rule that says that an address of "after" is new on purpose, or nullptr.
MapRule* FindRuleOfNew(std::vector<MapRule>& rules, const std::string& address) {
    std::string before;
    for (MapRule& rule : rules)
        if (rule.from == "-" && Matches(address, rule.to, before)) return &rule;
    return nullptr;
}

// ------------------------------------------------------------
// Detailed comparison, for the objects whose bytes differ
// ------------------------------------------------------------
// Both objects are written as JSON, which has every member of every object inside a canvas by name, and the two trees are
// walked side by side.

struct Node {
    enum Kind { kObject, kList, kNumber, kText } kind = kText;
    std::string text; // Of a text, or of a number as it was written
    double number = 0.;
    std::vector<std::pair<std::string, Node>> members;
    std::vector<Node> items;

    const Node* Find(const char* name) const {
        for (const auto& member : members)
            if (member.first == name) return &member.second;
        return nullptr;
    }
    std::string TextOf(const char* name) const {
        const Node* member = Find(name);
        return member ? member->text : "";
    }
};

/// @brief Reads the JSON that ROOT writes. No error handling beyond stopping at the end: the input always comes from TBufferJSON.
class JsonReader {
public:
    explicit JsonReader(const char* json) : p(json) {}
    Node Read() {
        Skip();
        Node node;
        if (*p == '{') {
            node.kind = Node::kObject;
            for (++p, Skip(); *p && *p != '}'; Skip()) {
                std::string name = ReadString();
                Skip(); // Over the colon
                node.members.emplace_back(std::move(name), Read());
            }
            if (*p) ++p;
        } else if (*p == '[') {
            node.kind = Node::kList;
            for (++p, Skip(); *p && *p != ']'; Skip()) node.items.push_back(Read());
            if (*p) ++p;
        } else if (*p == '"') {
            node.text = ReadString();
        } else { // Numbers, true, false, null, and the nan and inf that ROOT writes without quotes
            const char* start = p;
            while (*p && !std::strchr(",]} \n\t\r", *p)) ++p;
            node.text.assign(start, p);
            char* end = nullptr;
            node.number = std::strtod(node.text.c_str(), &end);
            if (!node.text.empty() && *end == '\0') node.kind = Node::kNumber;
        }
        return node;
    }

private:
    const char* p;
    void Skip() { while (*p && std::strchr(" \n\t\r,:", *p)) ++p; }
    std::string ReadString() {
        std::string out;
        for (++p; *p && *p != '"'; ++p) {
            if (*p == '\\' && p[1]) out += *p++;
            out += *p;
        }
        if (*p) ++p;
        return out;
    }
};

/// @brief The colours and the palette that ROOT stores with some canvases, but not with others: which ones depends on what the
///        program had drawn before.
bool IsColourList(const Node& node) {
    const std::string name = node.kind == Node::kObject && node.TextOf("_typename") == "TObjArray" ? node.TextOf("name") : "";
    return name == "ListOfColors" || name == "CurrentColorPalette";
}

/// @brief What a plot does not show is removed from the tree: the lists of colours, and the numbers that JSON gives to the
///        objects that appear twice (they count the colours too), which become "the same as the n-th object that is left".
void RemoveBookkeeping(Node& root) {
    std::vector<Node*> all;
    std::set<const Node*> removed;
    const std::function<void(Node&, bool)> number = [&](Node& node, bool isRemoved) {
        isRemoved |= IsColourList(node);
        if (node.kind == Node::kObject && !node.Find("$ref")) all.push_back(&node);
        if (isRemoved) removed.insert(&node);
        for (auto& member : node.members) number(member.second, isRemoved);
        for (Node& item : node.items) number(item, isRemoved);
    };
    number(root, false);
    std::map<const Node*, int> order;
    int nLeft = 0;
    for (const Node* node : all)
        if (!removed.count(node)) order[node] = nLeft++;
    const std::function<void(Node&)> clean = [&](Node& node) {
        if (Node* reference = const_cast<Node*>(node.Find("$ref"))) {
            const size_t target = static_cast<size_t>(reference->number);
            reference->kind = Node::kText;
            reference->text = target < all.size() && order.count(all[target]) ? "object " + std::to_string(order[all[target]]) : "?";
        }
        for (auto& member : node.members) clean(member.second);
        for (Node& item : node.items) clean(item);
    };
    clean(root);
    const std::function<void(Node&)> drop = [&](Node& node) {
        Node* items = const_cast<Node*>(node.Find("arr"));
        Node* options = const_cast<Node*>(node.Find("opt")); // A TList has the options of its objects in a second list
        for (size_t i = items ? items->items.size() : 0; i-- > 0;) {
            if (!IsColourList(items->items[i])) continue;
            items->items.erase(items->items.begin() + i);
            if (options && i < options->items.size()) options->items.erase(options->items.begin() + i);
        }
        for (auto& member : node.members) drop(member.second);
        for (Node& item : node.items) drop(item);
    };
    drop(root);
}

/// @brief The differences between two objects.
struct Findings {
    std::vector<std::string> lines; // The first ones
    size_t nDifferent = 0;          // All of them
    size_t nNames = 0;              // Internal names, and the IDs that ROOT gives to objects
    size_t nWithinTolerance = 0;
    double largest = 0.;            // Of the numbers, relative as in --tolerance

    void Add(const std::string& where, const std::string& what) {
        if (nDifferent++ < kMaxFindingsPerObject) lines.push_back((where.empty() ? "" : where + ": ") + what);
    }
};

/// @brief How to call an object inside a canvas: its class, and its name if it has one.
std::string Describe(const Node& node) {
    std::string name = node.TextOf("fName");
    if (name.empty()) name = node.TextOf("fTitle");
    if (name.empty()) name = node.TextOf("fLabel"); // Legend entries
    return node.TextOf("_typename") + (name.empty() ? "" : " \"" + name + "\"");
}

std::string Shorten(const std::string& text) { return text.size() <= 60 ? "\"" + text + "\"" : "\"" + text.substr(0, 57) + "...\""; }

/// @brief Exactly the same, internal names included.
bool AreEqual(const Node& a, const Node& b) {
    if (a.kind != b.kind || a.text != b.text || a.members.size() != b.members.size() || a.items.size() != b.items.size()) return false;
    for (size_t i = 0; i < a.members.size(); ++i)
        if (a.members[i].first != b.members[i].first || !AreEqual(a.members[i].second, b.members[i].second)) return false;
    for (size_t i = 0; i < a.items.size(); ++i)
        if (!AreEqual(a.items[i], b.items[i])) return false;
    return true;
}

/// @brief What a pad calculates from its limits and its size in pixels, which are compared: reporting both would be repetition.
bool IsDerived(const std::string& member) {
    static const std::set<std::string> derived = {"fXtoAbsPixelk", "fXtoPixelk", "fXtoPixel", "fYtoAbsPixelk", "fYtoPixelk", "fYtoPixel", "fUtoAbsPixelk",
                                                  "fUtoPixelk", "fUtoPixel", "fVtoAbsPixelk", "fVtoPixelk", "fVtoPixel", "fAbsPixeltoXk", "fPixeltoXk",
                                                  "fPixeltoX", "fAbsPixeltoYk", "fPixeltoYk", "fPixeltoY"};
    return derived.count(member) > 0;
}

/// @brief Compares two trees, and everything below them.
/// @param where  How to get here from the object of the file: the objects on the way (with their positions), then the members
/// @param scale  The largest number of the list that holds these two, or 0
struct TreeComparison {
    double tolerance;
    bool strict; // Internal names count
    Findings& out;

    void Compare(const Node& a, const Node& b, const std::string& where, double scale = 0., bool isTop = false) {
        if (a.kind != b.kind) out.Add(where, (a.text.empty() ? "a list or an object" : a.text) + " vs " + (b.text.empty() ? "a list or an object" : b.text));
        else if (a.kind == Node::kNumber) CompareNumbers(a, b, where, scale);
        else if (a.kind == Node::kList) CompareLists(a, b, where);
        else if (a.kind == Node::kObject) CompareObjects(a, b, where, isTop);
        else if (a.text != b.text) out.Add(where, Shorten(a.text) + " vs " + Shorten(b.text));
    }

private:
    static std::string Join(const std::string& where, const std::string& next) { return where.empty() ? next : where + " > " + next; }

    void CompareNumbers(const Node& a, const Node& b, const std::string& where, double scale) {
        if (a.text == b.text) return;
        const double difference = std::fabs(a.number - b.number), reference = std::max({scale, std::fabs(a.number), std::fabs(b.number)});
        const double relative = reference > 0. ? difference / reference : 0.; // A NaN against a number stays NaN, and fails the test below
        const bool isInteger = a.text.find_first_of(".e") == std::string::npos && b.text.find_first_of(".e") == std::string::npos; // A colour, a style, a count
        if (!isInteger && std::isfinite(relative)) out.largest = std::max(out.largest, relative);
        if (relative <= tolerance) {
            ++out.nWithinTolerance;
            return;
        }
        std::ostringstream what;
        what << a.text << " vs " << b.text;
        if (!isInteger && std::isfinite(relative)) what << " (relative difference " << std::setprecision(2) << relative << ")";
        out.Add(where, what.str());
    }

    void CompareLists(const Node& a, const Node& b, const std::string& where) {
        // Numbers: a bin that is almost empty should not decide how exact the list is, so they are judged against the largest one
        double largest = 0.;
        for (const Node* side : {&a, &b})
            for (const Node& item : side->items)
                if (item.kind == Node::kNumber && std::isfinite(item.number)) largest = std::max(largest, std::fabs(item.number));
        // Lists of different sizes: what they have in common at both ends is left out, and the rest was added or removed
        const size_t nA = a.items.size(), nB = b.items.size();
        size_t begin = 0, common = 0;
        if (nA != nB) {
            while (begin < std::min(nA, nB) && AreEqual(a.items[begin], b.items[begin])) ++begin;
            while (common < std::min(nA, nB) - begin && AreEqual(a.items[nA - 1 - common], b.items[nB - 1 - common])) ++common;
            const Node& longer = nA > nB ? a : b;
            const size_t nExtra = std::max(nA, nB) - std::min(nA, nB), first = std::min(nA, nB) - common; // After the pairs that may only have changed
            std::string which;
            for (size_t i = first; i < first + std::min<size_t>(nExtra, 3); ++i)
                if (longer.items[i].kind == Node::kObject) which += (which.empty() ? ": " : ", ") + PositionOf(i, longer.items[i]);
            out.Add(where, std::to_string(nA) + " vs " + std::to_string(nB) + " elements" + which + (which.empty() ? "" : nA > nB ? " only before" : " only after"));
        }
        for (size_t i = begin; i + common < std::min(nA, nB); ++i) {
            const bool isObject = a.items[i].kind == Node::kObject && a.items[i].Find("_typename");
            Compare(a.items[i], b.items[i], isObject ? Join(where, PositionOf(i, a.items[i])) : where + "[" + std::to_string(i) + "]", largest);
        }
    }

    static std::string PositionOf(size_t i, const Node& item) { return "#" + std::to_string(i) + " " + Describe(item); }

    void CompareObjects(const Node& a, const Node& b, const std::string& where, bool isTop) {
        if (a.TextOf("_typename") != b.TextOf("_typename")) {
            out.Add(where, Describe(a) + " vs " + Describe(b));
            return;
        }
        for (const auto& [name, value] : a.members) {
            const Node* other = b.Find(name.c_str());
            const std::string inside = name == "fPrimitives" || name == "arr" ? where : Join(where, name); // The lists that hold everything need no mention
            if (!other) out.Add(inside, "only before");
            else if (IsDerived(name)) continue;
            else if (name == "fUniqueID" || (name == "fName" && (isTop || !strict))) out.nNames += value.text != other->text; // On top, the map asked for it
            else Compare(value, *other, inside);
        }
        for (const auto& member : b.members)
            if (!a.Find(member.first.c_str())) out.Add(Join(where, member.first), "only after");
    }
};

/// @brief Makes ROOT write every digit, so that two numbers with the same text are the same number, and checks that it does: some
///        versions apply the format of the floats to the doubles, and a small difference would then go unnoticed.
bool SetExactNumbers() {
    TBufferJSON::SetFloatFormat("%.17g");
    TBufferJSON::SetDoubleFormat("%.17g");
    TH1D probe("probe", "", 1, 0., 1.);
    probe.GetArray()[1] = 1. / 3.;
    probe.GetArray()[2] = std::nextafter(1. / 3., 1.);
    const Node tree = JsonReader(TBufferJSON::ToJSON(&probe).Data()).Read();
    const Node* contents = tree.Find("fArray");
    const bool isExact = contents && contents->items.size() == 3 && contents->items[1].number == probe.GetArray()[1] && contents->items[2].number == probe.GetArray()[2];
    if (!isExact) std::cerr << "Error: this version of ROOT does not write numbers with every digit in JSON, so the comparison would not be exact\n";
    return isExact;
}

/// @brief Reads objects again for the detailed comparison, keeping the files open.
class ObjectReader {
public:
    bool ReadTree(const StoredObject& stored, Node& tree) {
        std::unique_ptr<TFile>& file = files[stored.file];
        if (!file) file.reset(TFile::Open(stored.file.c_str(), "READ"));
        const size_t slash = stored.path.rfind('/');
        TDirectory* folder = slash == std::string::npos ? file.get() : file->GetDirectory(stored.path.substr(0, slash).c_str());
        TKey* key = folder ? folder->GetKey(stored.path.substr(slash + 1).c_str(), stored.cycle) : nullptr;
        const std::unique_ptr<TObject> object(key ? key->ReadObj() : nullptr);
        if (!object) return false;
        const TString json = TBufferJSON::ToJSON(object.get());
        if (json.IsNull()) return false;
        tree = JsonReader(json.Data()).Read();
        RemoveBookkeeping(tree);
        return true;
    }

private:
    std::map<std::string, std::unique_ptr<TFile>> files;
};

// ------------------------------------------------------------
// Report
// ------------------------------------------------------------

enum Verdict { kIdentical, kSameDrawing, kWithinTolerance, kDifferent, kMissing, kNew, kNVerdicts };
const char* const VERDICT_NAMES[kNVerdicts] = {"identical", "same drawing", "within tol.", "DIFFERENT", "MISSING", "NEW"};

struct Report {
    size_t total[kNVerdicts] = {};
    std::map<std::string, std::array<size_t, kNVerdicts>> perFolder;
    std::vector<std::string> lines[kNVerdicts];

    /// @brief Counted under its file and its first two folders: enough to see which part of the code to look at.
    void Add(Verdict verdict, const std::string& address, const std::string& details = "") {
        const size_t colon = address.find(':'), start = colon == std::string::npos ? 0 : colon + 1;
        size_t end = address.find('/', start);
        if (end != std::string::npos) end = std::min(address.find('/', end + 1), address.rfind('/'));
        const std::string folder = end == std::string::npos ? address.substr(0, start) + "(top)" : address.substr(0, end);
        ++perFolder[folder].at(verdict);
        ++total[verdict];
        if (verdict != kIdentical) lines[verdict].push_back(address + details);
    }

    void Print(std::ostream& out, size_t maxLines) const {
        for (int v = kSameDrawing; v < kNVerdicts; ++v) {
            if (lines[v].empty() || (maxLines == kMaxPrinted && v <= kWithinTolerance)) continue; // The harmless ones only go to the report file
            out << "\n " << VERDICT_NAMES[v] << " (" << lines[v].size() << "):\n";
            for (size_t i = 0; i < std::min(maxLines, lines[v].size()); ++i) out << "   " << lines[v][i] << "\n";
            if (lines[v].size() > maxLines) out << "   ... and " << lines[v].size() - maxLines << " more\n";
        }
        // The folders where something differs, the ones with more differences first
        std::vector<std::pair<std::string, std::array<size_t, kNVerdicts>>> rows;
        size_t width = 6;
        for (const auto& row : perFolder)
            if (row.second[kIdentical] != std::accumulate(row.second.begin(), row.second.end(), size_t(0))) rows.push_back(row);
        if (rows.empty()) return;
        auto nOpen = [](const auto& row) { return row.second[kDifferent] + row.second[kMissing] + row.second[kNew]; };
        std::stable_sort(rows.begin(), rows.end(), [&](const auto& a, const auto& b) { return nOpen(a) > nOpen(b); });
        const size_t nRows = std::min(rows.size(), maxLines);
        for (size_t i = 0; i < nRows; ++i) width = std::max(width, rows[i].first.size());
        out << "\n Folders where not everything is identical:\n   " << std::left << std::setw(width) << "" << std::right;
        for (const char* name : VERDICT_NAMES) out << std::setw(14) << name;
        out << "\n";
        for (size_t i = 0; i < nRows; ++i) {
            out << "   " << std::left << std::setw(width) << rows[i].first << std::right;
            for (const size_t count : rows[i].second) out << std::setw(14) << count;
            out << "\n";
        }
        if (rows.size() > nRows) out << "   ... and " << rows.size() - nRows << " more\n";
    }
};

int main(int argc, char** argv) {
    std::vector<std::string> inputs;
    std::string mapName, reportName;
    double tolerance = 0.;
    bool strict = false, badArguments = false;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        const bool hasValue = i + 1 < argc;
        if (argument == "--map" && hasValue) mapName = argv[++i];
        else if (argument == "--report" && hasValue) reportName = argv[++i];
        else if (argument == "--tolerance" && hasValue) tolerance = std::atof(argv[++i]);
        else if (argument == "--strict") strict = true;
        else if (argument[0] == '-') badArguments = true;
        else inputs.push_back(argument);
    }
    if (badArguments || inputs.size() != 2) {
        std::cerr << "Usage: " << argv[0] << " <before> <after> [--map <file>] [--tolerance <t>] [--report <file>] [--strict]\n"
                  << "  <before> and <after> are two .root files, or two folders with them.\n";
        return 2;
    }

    ROOT::EnableThreadSafety();
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    if (!SetExactNumbers()) return 2;

    std::vector<MapRule> rules;
    if (!mapName.empty() && !ReadMap(mapName, rules)) return 2;
    std::map<std::string, std::string> files[2];
    ObjectMap objects[2];
    if (!FindFiles(inputs[0], files[0]) || !FindFiles(inputs[1], files[1])) return 2;
    if (files[0].count("") != files[1].count("")) {
        std::cerr << "Error: a file cannot be compared with a folder\n";
        return 2;
    }
    if (!ReadAll(files, objects)) return 2;
    std::cout << " Before : " << inputs[0] << " (" << objects[0].size() << " objects in " << files[0].size() << " file(s))\n"
              << " After  : " << inputs[1] << " (" << objects[1].size() << " objects in " << files[1].size() << " file(s))\n";

    if (objects[0].empty() || objects[1].empty()) {
        std::cerr << "Error: there is nothing to compare: no object at all in " << (objects[0].empty() ? inputs[0] : inputs[1]) << "\n";
        return 2;
    }

    Report report;
    ObjectReader reader;
    std::set<std::string> matched; // Addresses of "after" that some object of "before" corresponds to
    double largest = 0.;
    for (const auto& [address, before] : objects[0]) {
        std::string target = address;
        if (MapRule* rule = FindRule(rules, address, target)) {
            ++rule->nUsed;
            if (rule->to == "-") {
                if (!objects[1].count(address)) continue; // Removed, as intended
                report.Add(kDifferent, address, "\n      the map says that it was removed, but it is still there");
                matched.insert(address);
                continue;
            }
        }
        const std::string label = target == address ? address : address + " --> " + target;
        const auto found = objects[1].find(target);
        if (found == objects[1].end()) {
            report.Add(kMissing, address, target == address ? "" : "\n      expected at " + target);
            continue;
        }
        matched.insert(target);
        const StoredObject& after = found->second;
        if (before.hash == after.hash && before.length == after.length && before.className == after.className) {
            report.Add(kIdentical, address);
            continue;
        }
        Findings findings;
        Node trees[2];
        if (before.className != after.className) findings.Add("", "a " + before.className + " vs a " + after.className);
        else if (!reader.ReadTree(before, trees[0]) || !reader.ReadTree(after, trees[1])) findings.Add("", "the bytes differ, and the object cannot be read here");
        else TreeComparison{tolerance, strict, findings}.Compare(trees[0], trees[1], "", 0., true);
        // Nothing is taken as harmless without knowing what it is
        if (findings.nDifferent + findings.nNames + findings.nWithinTolerance == 0 && !before.hasColours && !after.hasColours)
            findings.Add("", "the bytes differ, but everything that can be read is the same");
        largest = std::max(largest, findings.largest);
        if (findings.nDifferent == 0) {
            const std::string names = findings.nNames ? "  (" + std::to_string(findings.nNames) + " internal names)" : "  (list of colours)";
            report.Add(findings.nWithinTolerance ? kWithinTolerance : kSameDrawing, label,
                       findings.nWithinTolerance ? Form("  (up to %.2g)", findings.largest) : names);
            continue;
        }
        std::string details;
        for (const std::string& line : findings.lines) details += "\n      " + line;
        if (findings.nDifferent > findings.lines.size()) details += "\n      ... and " + std::to_string(findings.nDifferent - findings.lines.size()) + " more";
        report.Add(kDifferent, label, details);
    }
    for (const auto& [address, after] : objects[1]) {
        if (matched.count(address)) continue;
        if (MapRule* rule = FindRuleOfNew(rules, address)) ++rule->nUsed; // New, as intended
        else report.Add(kNew, address);
    }

    report.Print(std::cout, kMaxPrinted);
    std::cout << "\n";
    for (int v = 0; v < kNVerdicts; ++v) std::cout << (v ? ", " : " ") << report.total[v] << " " << VERDICT_NAMES[v];
    if (largest > 0.) std::cout << ". Largest relative difference of a number: " << std::setprecision(2) << largest;
    std::cout << "\n";
    for (const MapRule& rule : rules)
        if (rule.nUsed == 0) std::cout << " Note: nothing matched this line of the map: " << rule.from << " " << rule.to << "\n";
    const bool isClosed = report.total[kDifferent] + report.total[kMissing] + report.total[kNew] == 0;
    std::cout << " RESULT: " << (isClosed ? "CLOSED" : "NOT CLOSED") << "\n";
    if (!reportName.empty()) {
        std::ofstream out(reportName);
        out << "Before: " << inputs[0] << "\nAfter : " << inputs[1] << "\nResult: " << (isClosed ? "CLOSED" : "NOT CLOSED") << "\n";
        report.Print(out, static_cast<size_t>(-1));
        if (!isClosed) std::cout << " Every difference: " << reportName << "\n";
    }
    return isClosed ? 0 : 1;
}
