// mw-build: closed-syncmer read graph with graded arcs. No arc is ever deleted.
// Independent implementation; derived from SparseUFG's sparse_syncmer_graph.cpp.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include "parallel_work.hpp"

namespace {

struct Key128 {
    uint64_t a = 0, b = 0;
    bool operator==(const Key128 &o) const { return a == o.a && b == o.b; }
    bool operator<(const Key128 &o) const { return a < o.a || (a == o.a && b < o.b); }
};
struct KeyHash {
    size_t operator()(const Key128 &x) const {
        uint64_t z = x.a ^ (x.b + 0x9e3779b97f4a7c15ULL + (x.a << 6) + (x.a >> 2));
        z ^= z >> 30; z *= 0xbf58476d1ce4e5b9ULL;
        z ^= z >> 27; z *= 0x94d049bb133111ebULL;
        z ^= z >> 31;
        return static_cast<size_t>(z);
    }
};

struct ReadRecord { std::string name, sequence; };

class FastaReader {
  public:
    explicit FastaReader(const std::string &path) : in_(path.c_str()) {
        if (!in_) throw std::runtime_error("cannot open reads: " + path);
    }
    bool next(ReadRecord &record) {
        record.name.clear(); record.sequence.clear();
        std::string line;
        if (!pending_.empty()) line.swap(pending_);
        else {
            while (std::getline(in_, line) && (line.empty() || line[0] != '>')) {}
            if (!in_ && (line.empty() || line[0] != '>')) return false;
        }
        if (line.empty() || line[0] != '>') return false;
        record.name = line.substr(1, line.find_first_of(" \t\r\n\v\f", 1) - 1);
        while (std::getline(in_, line)) {
            if (!line.empty() && line[0] == '>') { pending_ = line; break; }
            for (char c : line)
                if (!std::isspace(static_cast<unsigned char>(c)))
                    record.sequence.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
        }
        return true;
    }
  private:
    std::ifstream in_;
    std::string pending_;
};

// A read ID names one input record throughout counts, paths and optional ledgers.
// Validate only read inputs: bait contig names have their own scope.
void check_read_id(const std::string &name, std::unordered_set<std::string> &seen) {
    if (name.empty()) throw std::runtime_error("empty read ID; read IDs must be nonempty and unique");
    if (!seen.insert(name).second)
        throw std::runtime_error("duplicate read ID: " + name + "; read IDs must be nonempty and unique");
}

uint8_t base_code(char c) {
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return 4; }
}
char complement(char c) {
    switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; default: return 'N'; }
}
std::string reverse_complement(const std::string &s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = complement(s[i]);
    return r;
}
uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
uint64_t sequence_fingerprint(const std::string &s) {
    uint64_t h = 1469598103934665603ULL;
    for (unsigned char b : s) { h ^= b; h *= 1099511628211ULL; }
    return h;
}
void commit_output(std::ofstream &stream, const std::string &tmp, const std::string &final_path) {
    stream.flush();
    if (!stream) { stream.close(); std::remove(tmp.c_str()); throw std::runtime_error("failed while writing " + final_path); }
    stream.close();
    if (stream.fail()) { std::remove(tmp.c_str()); throw std::runtime_error("failed while closing " + final_path); }
    if (std::rename(tmp.c_str(), final_path.c_str()) != 0) { std::remove(tmp.c_str()); throw std::runtime_error("cannot commit " + final_path); }
}
std::string json_escape(const std::string &s) {
    std::string out;
    for (char c : s) {
        if (c == '\\' || c == '"') { out.push_back('\\'); out.push_back(c); }
        else if (c == '\n') out += "\\n";
        else out.push_back(c);
    }
    return out;
}

struct CompressedRead { std::vector<uint8_t> bases; std::vector<uint32_t> raw_start; };
CompressedRead encode_read(const std::string &raw, bool use_hpc) {
    CompressedRead h;
    h.bases.reserve(raw.size()); h.raw_start.reserve(raw.size());
    uint8_t previous = 5;
    for (size_t i = 0; i < raw.size(); ++i) {
        uint8_t b = base_code(raw[i]);
        if (use_hpc && b < 4 && b == previous) continue;
        h.bases.push_back(b);
        h.raw_start.push_back(static_cast<uint32_t>(i));
        previous = b < 4 ? b : 5;
    }
    return h;
}

struct Landmark { Key128 key; uint32_t hpos = 0, raw_start = 0, raw_end = 0; uint8_t orientation = 0; };
struct CachedRead { std::string name; uint64_t raw_length = 0, raw_fingerprint = 0; std::vector<Landmark> landmarks; };

// Shared SparseUFG/UFG occurrence ledger. The records precede graph compression
// and include unretained landmarks. Fixed-width little-endian fields avoid a
// per-occurrence text expansion and preserve raw/HPC coordinates exactly.
void write_le(std::ostream &out, uint64_t value, unsigned bytes) {
    for (unsigned i = 0; i < bytes; ++i) out.put(static_cast<char>((value >> (8 * i)) & 255));
}
class OccurrenceLedger {
    std::ofstream out_;
    std::string path_, tmp_;
    uint64_t reads_ = 0;
  public:
    OccurrenceLedger(const std::string &dir, int k, int s, bool hpc, uint32_t max_gap_factor) {
        path_ = dir + "occurrences.bin"; tmp_ = path_ + ".tmp";
        out_.open(tmp_.c_str(), std::ios::binary);
        if (!out_) throw std::runtime_error("cannot write " + tmp_);
        out_.write("SUFGOC01", 8);
        write_le(out_, k, 4); write_le(out_, s, 4);
        write_le(out_, hpc ? 1 : 0, 4); write_le(out_, max_gap_factor, 4); write_le(out_, 0, 8);
    }
    template<class Index>
    void append(const CachedRead &read, const Index &ids) {
        if (read.name.size() > UINT32_MAX || read.landmarks.size() > UINT32_MAX)
            throw std::runtime_error("occurrence ledger record exceeds 32-bit limits");
        write_le(out_, read.name.size(), 4); out_.write(read.name.data(), read.name.size());
        write_le(out_, read.raw_length, 8); write_le(out_, read.raw_fingerprint, 8);
        write_le(out_, read.landmarks.size(), 4);
        for (const Landmark &x : read.landmarks) {
            const auto found = ids.find(x.key);
            const uint64_t vertex = found == ids.end() ? UINT32_MAX : found->second;
            if (vertex >= UINT32_MAX && found != ids.end())
                throw std::runtime_error("too many vertices for occurrence ledger");
            write_le(out_, x.key.a, 8); write_le(out_, x.key.b, 8);
            write_le(out_, x.raw_start, 4); write_le(out_, x.raw_end, 4);
            write_le(out_, x.hpos, 4); write_le(out_, vertex, 4); write_le(out_, x.orientation, 1);
        }
        ++reads_;
    }
    void finish() {
        out_.seekp(24); write_le(out_, reads_, 8);
        commit_output(out_, tmp_, path_);
    }
};

struct Extractor {
    int k, s; bool use_hpc;
    uint64_t pow1 = 1, pow2 = 1;
    static const uint64_t B1 = 0x9e3779b185ebca87ULL;
    static const uint64_t B2 = 0xc2b2ae3d27d4eb4fULL;
    Extractor(int k_, int s_, bool hpc) : k(k_), s(s_), use_hpc(hpc) {
        if (s <= 0 || s > 31 || k <= s) throw std::runtime_error("require 0 < s <= 31 and k > s");
        for (int i = 0; i < k; ++i) { pow1 *= B1; pow2 *= B2; }
    }
    Key128 substring_hash(const std::vector<uint64_t> &p1, const std::vector<uint64_t> &p2, size_t pos) const {
        return Key128{p1[pos + k] - p1[pos] * pow1, p2[pos + k] - p2[pos] * pow2};
    }
    std::vector<Landmark> extract(const std::string &raw) const {
        const CompressedRead h = encode_read(raw, use_hpc);
        const size_t n = h.bases.size();
        std::vector<Landmark> result;
        if (n < static_cast<size_t>(k)) return result;
        std::vector<uint32_t> invalid(n + 1, 0);
        std::vector<uint8_t> rc(n, 4);
        std::vector<uint64_t> p1(n + 1, 0), p2(n + 1, 0), r1(n + 1, 0), r2(n + 1, 0);
        for (size_t i = 0; i < n; ++i) {
            invalid[i + 1] = invalid[i] + (h.bases[i] >= 4);
            uint64_t v = h.bases[i] < 4 ? h.bases[i] + 1 : 5;
            p1[i + 1] = p1[i] * B1 + v; p2[i + 1] = p2[i] * B2 + v;
            uint8_t b = h.bases[n - 1 - i];
            rc[i] = b < 4 ? 3 - b : 4;
            uint64_t rv = rc[i] < 4 ? rc[i] + 1 : 5;
            r1[i + 1] = r1[i] * B1 + rv; r2[i + 1] = r2[i] * B2 + rv;
        }
        const size_t n_smer = n - s + 1;
        std::vector<uint64_t> smer(n_smer, std::numeric_limits<uint64_t>::max());
        uint64_t f = 0, r = 0;
        const uint64_t mask = s == 32 ? ~0ULL : ((1ULL << (2 * s)) - 1);
        const int shift = 2 * (s - 1);
        size_t valid = 0;
        for (size_t i = 0; i < n; ++i) {
            uint8_t b = h.bases[i];
            if (b >= 4) { f = r = 0; valid = 0; continue; }
            f = ((f << 2) | b) & mask;
            r = (r >> 2) | (static_cast<uint64_t>(3 - b) << shift);
            ++valid;
            if (valid >= static_cast<size_t>(s)) smer[i - s + 1] = std::min(mix64(f), mix64(r));
        }
        const size_t width = static_cast<size_t>(k - s + 1);
        std::deque<size_t> minima_left, minima_right;
        for (size_t j = 0; j < n_smer; ++j) {
            while (!minima_left.empty() && minima_left.front() + width <= j) minima_left.pop_front();
            while (!minima_right.empty() && minima_right.front() + width <= j) minima_right.pop_front();
            if (smer[j] != std::numeric_limits<uint64_t>::max()) {
                while (!minima_left.empty() && smer[j] < smer[minima_left.back()]) minima_left.pop_back();
                minima_left.push_back(j);
                while (!minima_right.empty() && smer[j] <= smer[minima_right.back()]) minima_right.pop_back();
                minima_right.push_back(j);
            }
            if (j + 1 < width) continue;
            const size_t start = j + 1 - width;
            if (invalid[start + k] != invalid[start] || minima_left.empty()) continue;
            const Key128 forward = substring_hash(p1, p2, start);
            const size_t rc_start = n - (start + k);
            const Key128 reverse = substring_hash(r1, r2, rc_start);
            Landmark x;
            if (reverse < forward) { x.key = reverse; x.orientation = 1; }
            else { x.key = forward; x.orientation = 0; }
            const size_t m = x.orientation ? minima_right.front() : minima_left.front();
            if (m != start && m != j) continue;
            x.hpos = static_cast<uint32_t>(start);
            x.raw_start = h.raw_start[start];
            x.raw_end = start + k < n ? h.raw_start[start + k] : static_cast<uint32_t>(raw.size());
            result.push_back(x);
        }
        return result;
    }
};

struct Vertex { Key128 key; uint32_t coverage = 0, reads = 0; std::string sequence; };
struct Pair64 {
    uint64_t a = 0, b = 0;
    bool operator==(const Pair64 &o) const { return a == o.a && b == o.b; }
    bool operator<(const Pair64 &o) const { return a < o.a || (a == o.a && b < o.b); }
};
struct PairHash { size_t operator()(const Pair64 &x) const { return static_cast<size_t>(mix64(x.a ^ (mix64(x.b) + 0x517cc1b727220a95ULL))); } };

struct Arc {
    uint64_t from = 0, to = 0;
    uint32_t coverage = 0, reads = 0, overlap_forward = 0, gap_forward = 0;  // coverage = occurrences
    std::string extension_forward, extension_reverse;
    double f_out = 0.0, f_in = 0.0;
    bool backbone = false;
    bool internal = false;
    std::string grade;
};
Pair64 canonical_arc(uint64_t from, uint64_t to, bool &forward) {
    Pair64 x{from, to}, rc{to ^ 1ULL, from ^ 1ULL};
    if (rc < x) { forward = false; return rc; }
    forward = true; return x;
}

uint32_t empirical_coverage_peak(const std::unordered_map<Key128, uint32_t, KeyHash> &counts) {
    std::map<unsigned, uint64_t> bin_mass;
    std::map<unsigned, std::vector<uint32_t> > bin_values;
    for (const auto &entry : counts) {
        const uint32_t c = entry.second;
        if (c < 4) continue;
        unsigned bin = 0; uint32_t z = c;
        while (z >>= 1) ++bin;
        bin_mass[bin] += c; bin_values[bin].push_back(c);
    }
    if (bin_mass.empty()) return 3;
    unsigned best = bin_mass.begin()->first;
    for (const auto &x : bin_mass) if (x.second > bin_mass[best]) best = x.first;
    std::vector<uint32_t> values = bin_values[best];
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
}

int s_for_k(int k) { return std::min(31, std::max(9, k / 7)); }
const int K_LADDER[] = {31, 51, 101, 151, 201, 301};
struct LadderRow { int k = 0, s = 0; uint32_t peak = 0; double retention = 0.0; };

std::vector<LadderRow> run_ladder(const std::vector<std::string> &seqs, bool use_hpc) {
    std::vector<LadderRow> rows; uint32_t peak31 = 0;
    for (int k : K_LADDER) {
        Extractor ex(k, s_for_k(k), use_hpc);
        std::unordered_map<Key128, uint32_t, KeyHash> counts;
        for (const std::string &seq : seqs) for (const Landmark &x : ex.extract(seq)) ++counts[x.key];
        LadderRow row; row.k = k; row.s = s_for_k(k); row.peak = empirical_coverage_peak(counts);
        if (k == 31) peak31 = row.peak;
        row.retention = peak31 ? static_cast<double>(row.peak) / peak31 : 0.0;
        rows.push_back(row);
    }
    return rows;
}
int choose_k(const std::vector<LadderRow> &rows) {
    int best = 31;
    for (const LadderRow &r : rows) { if (r.retention >= 0.95) best = r.k; else break; }
    return best;
}

struct Unitig { std::vector<uint64_t> states; std::string sequence; double coverage = 0; };
struct ArcRef { uint64_t to; size_t arc_index; bool forward; };

std::string oriented_vertex_sequence(const Vertex &v, uint64_t state) {
    return (state & 1ULL) ? reverse_complement(v.sequence) : v.sequence;
}
bool exact_oriented_overlap(const std::string &left, char lo, const std::string &right, char ro, uint32_t overlap) {
    if (overlap > left.size() || overlap > right.size()) return false;
    for (size_t i = 0; i < overlap; ++i) {
        const size_t lp = left.size() - overlap + i;
        const char a = lo == '+' ? left[lp] : complement(left[left.size() - 1 - lp]);
        const char b = ro == '+' ? right[i] : complement(right[right.size() - 1 - i]);
        if (a != b) return false;
    }
    return true;
}

struct Options {
    std::string reads, out_dir, thread_dir;
    bool recruit = false;                                        // --recruit: bait-landmark recruitment, no graph
    std::vector<std::pair<std::string, std::string> > baits;    // --bait NAME=FILE (repeatable)
    int threads = 1;
    uint32_t min_landmarks = 2;
    int k = 0, s = 0;
    uint32_t min_count = 3, max_gap_factor = 4;
    bool use_hpc = true;
    bool evidence_ledger = false;
    bool lossless = false;                                       // --lossless: write lossless/ graph stage
    double ladder_fraction = 0.10;
    size_t ladder_min_reads = 2000;
};

Options parse_options(int argc, char **argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto value = [&](const std::string &name) -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + name);
            return argv[++i];
        };
        if (a == "--reads") o.reads = value(a);
        else if (a == "--out") o.out_dir = value(a);
        else if (a == "--k") o.k = std::stoi(value(a));
        else if (a == "--s") o.s = std::stoi(value(a));
        else if (a == "--min-count") o.min_count = std::stoul(value(a));
        else if (a == "--max-gap-factor") o.max_gap_factor = std::stoul(value(a));
        else if (a == "--no-hpc") o.use_hpc = false;
        else if (a == "--evidence-ledger") o.evidence_ledger = true;
        else if (a == "--lossless") o.lossless = true;
        else if (a == "--thread") o.thread_dir = value(a);
        else if (a == "--recruit") o.recruit = true;
        else if (a == "--bait") {
            const std::string v = value(a); const size_t eq = v.find('=');
            if (eq == std::string::npos || eq == 0 || eq + 1 == v.size()) throw std::runtime_error("--bait needs NAME=FILE");
            o.baits.emplace_back(v.substr(0, eq), v.substr(eq + 1));
        }
        else if (a == "--threads") o.threads = std::stoi(value(a));
        else if (a == "--min-landmarks") o.min_landmarks = std::stoul(value(a));
        else if (a == "--version") { std::cout << "mw-build " MW_VERSION "\n"; std::exit(0); }
        else throw std::runtime_error("unknown argument: " + a);
    }
    if (o.reads.empty() || o.out_dir.empty())
        throw std::runtime_error("usage: mw-build --reads READS.fa --out DIR [--k K] [--s S] [--min-count 3]\n"
                                 "       mw-build --thread GRAPH_DIR --reads READS.fa --out DIR\n"
                                 "       mw-build --recruit --bait NAME=BAIT.fa [--bait ...] --reads READS.fa --out DIR --k K [--s S] [--threads N] [--min-landmarks 2]");
    if (o.k < 0 || (o.k > 0 && o.k < 21)) throw std::runtime_error("--k must be 0 (auto) or >= 21");
    if (o.min_count < 1) throw std::runtime_error("--min-count must be >= 1");
    if (o.threads < 1) throw std::runtime_error("--threads must be >= 1");
    if (o.recruit) {
        if (o.baits.empty()) throw std::runtime_error("--recruit needs at least one --bait NAME=FILE");
        if (o.k < 21) throw std::runtime_error("--recruit needs an explicit --k (>= 21); the bait does not choose k");
        if (o.min_landmarks < 1) throw std::runtime_error("--min-landmarks must be >= 1");
        if (o.threads < 1) throw std::runtime_error("--threads must be >= 1");
    }
    return o;
}

}  // namespace

namespace {

// Thread reads through an existing graph: extract landmarks with the graph's k/s, keep
// those that are graph vertices, and emit read paths / arc counts in the graph's own
// coordinates. The graph is never modified.
int thread_reads(const Options &opt) {
    const std::string dir = opt.thread_dir + (opt.thread_dir.back() == '/' ? "" : "/");
    const std::string out = opt.out_dir + (opt.out_dir.back() == '/' ? "" : "/");
    std::filesystem::create_directories(opt.out_dir);
    // k, s, hpc from build.json (flat file; a tiny scan is enough)
    int k = 0, s = 0; bool hpc = true;
    uint32_t max_gap_factor = opt.max_gap_factor;
    {
        std::ifstream j((dir + "build.json").c_str());
        if (!j) throw std::runtime_error("cannot open " + dir + "build.json");
        std::string line;
        while (std::getline(j, line)) {
            auto grab = [&](const std::string &name) -> std::string {
                size_t p = line.find("\"" + name + "\":");
                if (p == std::string::npos) return "";
                p = line.find(':', p) + 1;
                while (p < line.size() && line[p] == ' ') ++p;
                size_t e = line.find_first_of(",}\n", p);
                return line.substr(p, e - p);
            };
            // top-level keys sit at the start of their own line; the k_ladder line also
            // contains "k"/"s" pairs and must not be read
            const size_t first = line.find_first_not_of(' ');
            const std::string head = first == std::string::npos ? "" : line.substr(first, 7);
            if (head.rfind("\"k\":", 0) == 0) k = std::stoi(grab("k"));
            else if (head.rfind("\"s\":", 0) == 0) s = std::stoi(grab("s"));
            else if (head.rfind("\"hpc\":", 0) == 0) hpc = grab("hpc") == "true";
            else if (line.find("\"max_gap_factor\":") != std::string::npos)
                max_gap_factor = std::stoul(grab("max_gap_factor"));
        }
        if (k <= 0 || s <= 0) throw std::runtime_error("k/s not found in build.json");
    }
    // graph vertices: key -> (vertex, unitig, rank, orient bit, pos_start, pos_end)
    struct GV { uint64_t uid = 0; uint32_t rank = 0, pos_start = 0, pos_end = 0; uint8_t orient = 0; };
    std::unordered_map<Key128, uint64_t, KeyHash> ids;
    std::vector<GV> gv;
    std::vector<size_t> unitig_size;
    {
        std::ifstream t((dir + "unitig_landmarks.tsv").c_str());
        if (!t) throw std::runtime_error("cannot open " + dir + "unitig_landmarks.tsv");
        std::string line; std::getline(t, line);
        if (line.find("key_a") == std::string::npos) throw std::runtime_error("graph was built without landmark keys; rebuild it");
        while (std::getline(t, line)) {
            std::istringstream in(line);
            std::string unitig; uint32_t rank, ps, pe, cnt, rd; uint64_t v; int orient; uint64_t ka, kb;
            in >> unitig >> rank >> v >> ps >> pe >> cnt >> rd >> orient >> ka >> kb;
            const uint64_t uid = std::stoull(unitig.substr(1));
            if (v >= gv.size()) gv.resize(v + 1);
            gv[v] = GV{uid, rank, ps, pe, static_cast<uint8_t>(orient)};
            ids[Key128{ka, kb}] = v;
            if (uid >= unitig_size.size()) unitig_size.resize(uid + 1, 0);
            unitig_size[uid] = std::max<size_t>(unitig_size[uid], rank + 1);
        }
    }
    const Extractor extractor(k, s, hpc);
    auto placement_of = [&](uint64_t st) {
        const GV &g = gv[st >> 1];
        return std::make_pair(g.uid, (st & 1ULL) == g.orient ? '+' : '-');
    };
    std::unordered_map<Pair64, Arc, PairHash> arc_map;
    std::vector<std::vector<uint64_t> > read_states;
    std::vector<std::vector<uint32_t> > read_rs, read_re;   // raw read coordinates of each retained landmark
    std::vector<std::string> read_names;
    std::vector<uint32_t> vertex_reads(gv.size(), 0), vertex_occ(gv.size(), 0);
    uint64_t n_reads = 0, n_bases = 0, n_hits = 0;
    {
        // reads are scanned in batches; landmark extraction and vertex lookup run on --threads
        // workers, everything that accumulates (counts, arcs, paths, the ledger) is merged in
        // input order by this thread, so the outputs do not depend on the thread count
        FastaReader r(opt.reads);
        std::unordered_set<Pair64, PairHash> seen; std::vector<uint64_t> seen_v;
        std::unique_ptr<OccurrenceLedger> ledger;
        if (opt.evidence_ledger) ledger.reset(new OccurrenceLedger(out, k, s, hpc, max_gap_factor));
        std::unordered_set<std::string> read_ids;
        const int T = std::max(1, opt.threads);
        struct PerRead { std::vector<Landmark> lm, retained; std::vector<uint64_t> states; std::vector<uint32_t> rs, re; };
        std::vector<ReadRecord> batch; batch.reserve(20000);
        std::vector<PerRead> res;
        bool more = true;
        while (more) {
            batch.clear(); size_t bases = 0;
            while (bases < (256ULL << 20) && batch.size() < 20000) {
                ReadRecord rec;
                if (!r.next(rec)) { more = false; break; }
                check_read_id(rec.name, read_ids);
                bases += rec.sequence.size(); batch.push_back(std::move(rec));
            }
            if (batch.empty()) break;
            res.assign(batch.size(), PerRead());
            auto work = [&](size_t t) {
                for (size_t i = t; i < batch.size(); i += static_cast<size_t>(T)) {
                    PerRead &p = res[i];
                    p.lm = extractor.extract(batch[i].sequence);
                    for (const Landmark &x : p.lm) {
                        auto f = ids.find(x.key);
                        if (f == ids.end()) continue;
                        p.retained.push_back(x);
                        p.states.push_back((f->second << 1) | x.orientation);
                        p.rs.push_back(x.raw_start); p.re.push_back(x.raw_end);
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 1; t < T; ++t) pool.emplace_back(work, static_cast<size_t>(t));
            work(0);
            for (std::thread &th : pool) th.join();
            for (size_t bi = 0; bi < batch.size(); ++bi) {
                const ReadRecord &rec = batch[bi];
                PerRead &p = res[bi];
                ++n_reads; n_bases += rec.sequence.size();
                if (ledger) ledger->append(CachedRead{rec.name, rec.sequence.size(), sequence_fingerprint(rec.sequence), p.lm}, ids);
                seen.clear(); seen_v.clear();
                const std::vector<Landmark> &retained = p.retained;
                std::vector<uint64_t> &states = p.states;
                for (uint64_t st : states) { ++vertex_occ[st >> 1]; seen_v.push_back(st >> 1); }
                std::sort(seen_v.begin(), seen_v.end());
                seen_v.erase(std::unique(seen_v.begin(), seen_v.end()), seen_v.end());
                for (uint64_t v : seen_v) ++vertex_reads[v];
                n_hits += retained.size();
                for (size_t i = 1; i < retained.size(); ++i) {
                    const Landmark &left = retained[i - 1], &right = retained[i];
                    if (right.hpos <= left.hpos ||
                        static_cast<uint64_t>(right.hpos - left.hpos) > static_cast<uint64_t>(k) * max_gap_factor) continue;
                    bool fwd = true;
                    const Pair64 key = canonical_arc(states[i - 1], states[i], fwd);
                    Arc &arc = arc_map[key];
                    if (arc.coverage == 0) { arc.from = key.a; arc.to = key.b; }
                    ++arc.coverage;
                    if (seen.insert(key).second) ++arc.reads;
                }
                read_states.push_back(std::move(states));
                read_rs.push_back(std::move(p.rs)); read_re.push_back(std::move(p.re));
                read_names.push_back(rec.name);
            }
        }
        if (ledger) ledger->finish();
    }
    // thread_arcs.tsv in the graph's (unitig, rank, dir) coordinates
    {
        const std::string path = out + "thread_arcs.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "from_unitig\tfrom_rank\tfrom_dir\tto_unitig\tto_rank\tto_dir\treads\tocc\n";
        std::vector<const Arc *> arcs;
        for (const auto &e : arc_map) arcs.push_back(&e.second);
        std::sort(arcs.begin(), arcs.end(), [](const Arc *x, const Arc *y) { return x->from < y->from || (x->from == y->from && x->to < y->to); });
        for (const Arc *a : arcs) {
            auto pa = placement_of(a->from), pb = placement_of(a->to);
            t << 'n' << pa.first << '\t' << gv[a->from >> 1].rank << '\t' << pa.second
              << "\tn" << pb.first << '\t' << gv[a->to >> 1].rank << '\t' << pb.second
              << '\t' << a->reads << '\t' << a->coverage << '\n';
        }
        commit_output(t, tmp, path);
    }
    {
        const std::string path = out + "thread_landmarks.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "unitig\trank\tvertex\treads\tocc\n";
        for (uint64_t v = 0; v < gv.size(); ++v)
            t << 'n' << gv[v].uid << '\t' << gv[v].rank << '\t' << v << '\t' << vertex_reads[v] << '\t' << vertex_occ[v] << '\n';
        commit_output(t, tmp, path);
    }
    // read_paths.tsv, same format and run rules as a build
    {
        const std::string path = out + "read_paths.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "read\tpath\tread_coords\n";
        for (size_t ri = 0; ri < read_states.size(); ++ri) {
            t << read_names[ri] << '\t';
            const std::vector<uint64_t> &st = read_states[ri];
            const std::vector<uint32_t> &crs = read_rs[ri], &cre = read_re[ri];
            if (st.empty()) { t << ".\t.\n"; continue; }
            std::ostringstream runs, coords; bool first = true; size_t i = 0;
            while (i < st.size()) {
                auto p = placement_of(st[i]);
                size_t j = i;
                while (j + 1 < st.size()) {
                    auto q = placement_of(st[j + 1]);
                    if (q.first != p.first || q.second != p.second) break;
                    const GV &c = gv[st[j] >> 1], &n = gv[st[j + 1] >> 1];
                    bool contiguous;
                    if (p.second == '+') contiguous = n.rank > c.rank && n.pos_start <= c.pos_end + 2000;
                    else contiguous = n.rank < c.rank && n.pos_end + 2000 >= c.pos_start;
                    if (!contiguous) break;
                    ++j;
                }
                if (!first) { runs << ';'; coords << ';'; }
                runs << 'n' << p.first << p.second << ':';
                coords << 'n' << p.first << p.second << ':';
                const int dir = p.second == '+' ? 1 : -1;
                uint32_t ra = gv[st[i] >> 1].rank, rb = ra; bool first_range = true; size_t qa = i;
                for (size_t q = i + 1; q <= j; ++q) {
                    const uint32_t rq = gv[st[q] >> 1].rank;
                    if (static_cast<long>(rq) == static_cast<long>(rb) + dir) { rb = rq; continue; }
                    runs << (first_range ? "" : ",") << ra << '-' << rb;
                    coords << (first_range ? "" : ",") << crs[qa] << '-' << cre[q - 1];
                    first_range = false; ra = rb = rq; qa = q;
                }
                runs << (first_range ? "" : ",") << ra << '-' << rb;
                coords << (first_range ? "" : ",") << crs[qa] << '-' << cre[j];
                first = false; i = j + 1;
            }
            t << runs.str() << '\t' << coords.str() << '\n';
        }
        commit_output(t, tmp, path);
    }
    {
        const std::string path = out + "thread_summary.json", tmp = path + ".tmp";
        std::ofstream j(tmp.c_str());
        size_t with_path = 0;
        for (const auto &st : read_states) with_path += !st.empty();
        j << "{\n  \"schema\": \"mitoweaver-thread-0.1\",\n  \"graph\": \"" << json_escape(opt.thread_dir) << "\",\n"
          << "  \"reads\": \"" << json_escape(opt.reads) << "\",\n  \"k\": " << k << ",\n  \"s\": " << s << ",\n"
          << "  \"n_reads\": " << n_reads << ",\n  \"n_bases\": " << n_bases << ",\n"
          << "  \"reads_with_landmarks\": " << with_path << ",\n  \"landmark_hits\": " << n_hits << ",\n"
          << "  \"n_arcs\": " << arc_map.size() << "\n}\n";
        commit_output(j, tmp, path);
    }
    std::cerr << "[mw-build thread] reads=" << n_reads << " with_landmarks=" << [&]{size_t c=0; for (auto &s: read_states) c += !s.empty(); return c;}()
              << " arcs=" << arc_map.size() << '\n';
    return 0;
}

// Recruit reads with bait landmarks. Every landmark (closed syncmer with the given k/s) of each
// bait FASTA is indexed; a read is recruited when at least --min-landmarks of its landmark
// occurrences belong to one bait. Reads are scanned once in batches spread over --threads
// workers and recruited reads are written in input order. No graph is built, no read changed.
int recruit_reads(const Options &opt) {
    const std::string out = opt.out_dir + (opt.out_dir.back() == '/' ? "" : "/");
    std::filesystem::create_directories(opt.out_dir);
    const int s = opt.s > 0 ? opt.s : s_for_k(opt.k);
    const Extractor extractor(opt.k, s, opt.use_hpc);
    struct Bait { std::string name, file; std::unordered_set<Key128, KeyHash> keys; uint64_t n_seq = 0, n_bases = 0, n_landmarks = 0; };
    std::vector<Bait> baits;
    // bait_landmarks.tsv: every landmark of every bait sequence with its key, so that graph
    // unitigs can later be labelled by key membership (the same landmark definition as here)
    const std::string bl_path = out + "bait_landmarks.tsv", bl_tmp = bl_path + ".tmp";
    std::ofstream bl(bl_tmp.c_str());
    bl << "bait\tsequence\tpos_start\tpos_end\torient\tkey_a\tkey_b\n";
    for (const auto &nf : opt.baits) {
        Bait b; b.name = nf.first; b.file = nf.second;
        FastaReader r(b.file); ReadRecord rec;
        while (r.next(rec)) {
            ++b.n_seq; b.n_bases += rec.sequence.size();
            for (const Landmark &x : extractor.extract(rec.sequence)) {
                b.keys.insert(x.key); ++b.n_landmarks;
                bl << b.name << '\t' << rec.name << '\t' << x.raw_start << '\t' << x.raw_end << '\t' << int(x.orientation)
                   << '\t' << x.key.a << '\t' << x.key.b << '\n';
            }
        }
        baits.push_back(std::move(b));
    }
    commit_output(bl, bl_tmp, bl_path);
    const size_t nb = baits.size();
    const int T = std::max(1, opt.threads);
    const std::string fa_path = out + "recruited.fa", fa_tmp = fa_path + ".tmp";
    const std::string hits_path = out + "hits.tsv", hits_tmp = hits_path + ".tmp";
    const std::string ids_path = out + "recruited.ids", ids_tmp = ids_path + ".tmp";
    std::ofstream fa(fa_tmp.c_str()), hits(hits_tmp.c_str()), ids(ids_tmp.c_str());
    hits << "read\tlength";
    for (const Bait &b : baits) hits << "\tn_" << b.name;
    hits << "\trecruited\n";
    uint64_t n_reads = 0, n_bases = 0, n_with_hits = 0, n_recruited = 0, recruited_bases = 0, n_multi = 0;
    std::vector<uint64_t> per_bait(nb, 0);
    FastaReader r(opt.reads);
    std::unordered_set<std::string> read_ids;
    std::vector<ReadRecord> batch; batch.reserve(20000);
    std::vector<std::vector<uint32_t> > counts;
    bool more = true;
    while (more) {
        batch.clear(); size_t bases = 0;
        while (bases < (256ULL << 20) && batch.size() < 20000) {
            ReadRecord rec;
            if (!r.next(rec)) { more = false; break; }
            check_read_id(rec.name, read_ids);
            bases += rec.sequence.size(); batch.push_back(std::move(rec));
        }
        if (batch.empty()) break;
        counts.assign(batch.size(), std::vector<uint32_t>(nb, 0));
        auto work = [&](size_t t) {
            for (size_t i = t; i < batch.size(); i += static_cast<size_t>(T)) {
                const std::vector<Landmark> lm = extractor.extract(batch[i].sequence);
                for (const Landmark &x : lm)
                    for (size_t j = 0; j < nb; ++j)
                        if (baits[j].keys.count(x.key)) ++counts[i][j];
            }
        };
        std::vector<std::thread> pool;
        for (int t = 1; t < T; ++t) pool.emplace_back(work, static_cast<size_t>(t));
        work(0);
        for (std::thread &th : pool) th.join();
        for (size_t i = 0; i < batch.size(); ++i) {
            ++n_reads; n_bases += batch[i].sequence.size();
            bool any = false, taken = false; size_t n_pass = 0;
            for (size_t j = 0; j < nb; ++j) {
                if (counts[i][j] > 0) any = true;
                if (counts[i][j] >= opt.min_landmarks) { taken = true; ++per_bait[j]; ++n_pass; }
            }
            if (n_pass > 1) ++n_multi;
            if (!any) continue;
            ++n_with_hits;
            hits << batch[i].name << '\t' << batch[i].sequence.size();
            for (size_t j = 0; j < nb; ++j) hits << '\t' << counts[i][j];
            hits << '\t' << (taken ? 1 : 0) << '\n';
            if (taken) {
                ++n_recruited; recruited_bases += batch[i].sequence.size();
                fa << '>' << batch[i].name << '\n' << batch[i].sequence << '\n';
                ids << batch[i].name << '\n';
            }
        }
    }
    commit_output(fa, fa_tmp, fa_path);
    commit_output(hits, hits_tmp, hits_path);
    commit_output(ids, ids_tmp, ids_path);
    {
        const std::string path = out + "recruit.json", tmp = path + ".tmp";
        std::ofstream j(tmp.c_str());
        j << "{\n  \"schema\": \"mitoweaver-recruit-0.1\",\n  \"reads\": \"" << json_escape(opt.reads) << "\",\n"
          << "  \"k\": " << opt.k << ",\n  \"s\": " << s << ",\n  \"hpc\": " << (opt.use_hpc ? "true" : "false") << ",\n"
          << "  \"min_landmarks\": " << opt.min_landmarks << ",\n  \"threads\": " << T << ",\n  \"baits\": [";
        for (size_t b = 0; b < nb; ++b)
            j << (b ? ",\n    " : "\n    ") << "{\"name\": \"" << json_escape(baits[b].name) << "\", \"file\": \"" << json_escape(baits[b].file)
              << "\", \"n_seq\": " << baits[b].n_seq << ", \"n_bases\": " << baits[b].n_bases << ", \"n_landmarks\": " << baits[b].n_landmarks
              << ", \"n_keys\": " << baits[b].keys.size() << ", \"recruited\": " << per_bait[b] << "}";
        j << "\n  ],\n  \"n_reads\": " << n_reads << ",\n  \"n_bases\": " << n_bases << ",\n  \"reads_with_hits\": " << n_with_hits
          << ",\n  \"recruited\": " << n_recruited << ",\n  \"recruited_bases\": " << recruited_bases
          << ",\n  \"recruited_by_more_than_one_bait\": " << n_multi << "\n}\n";
        commit_output(j, tmp, path);
    }
    std::cerr << "[mw-build recruit] reads=" << n_reads << " with_hits=" << n_with_hits << " recruited=" << n_recruited << '\n';
    return 0;
}


// ---- lossless graph stage -------------------------------------------------------------------
// Specification: mitoweaver/reference.py (every tie is broken by ascending state / node order, so
// the two implementations must agree exactly). No abundance share decides topology:
//   topology arcs >= min_reads distinct reads; skip arcs (target reachable from source through other
//   arcs within SKIP_DEPTH steps) removed; compaction merges 1-out -> 1-in chains only; tips (dead
//   ends <= TIP_BP at a branching attachment), bulges (a weaker branch reaching a node also reached from
//   the heaviest branch within BULGE_REACH bp, measured to the node START, with length difference
//   <= BULGE_DIFF) and orphans are classified until stable. Oriented node id = node * 2 + (0 '+', 1 '-').
int lossless_stage(const std::string &out_root, const std::vector<Vertex> &vertices, const std::vector<Arc> &arcs,
                   const std::vector<std::vector<uint64_t> > &read_states, const std::vector<std::string> &read_names,
                   uint32_t min_reads, int threads = 1) {
    const int SKIP_DEPTH = 12;
    const long TIP_BP = 1000, BULGE_REACH = 3000, BULGE_DIFF = 100, FILL_LIMIT = 1000;
    const double SKIP_JOIN = 1.0;    // a skip arc's way round: every arc with >= SKIP_JOIN x the skip arc's reads
    const size_t REACH_NODES = 5000;  // a bubble search stops discovering nodes after this many (nuclear tangles)
    const double BULGE_JOIN = 0.5;   // a branch rejoins only along arcs with >= BULGE_JOIN x its own first arc's reads
    const std::string out = out_root + "lossless/";
    std::filesystem::create_directories(out_root + "lossless");   // no trailing slash: libstdc++ 8 skips it silently
    const size_t V = vertices.size(), n_states = V * 2;
    std::vector<long> vlen(V);
    for (size_t v = 0; v < V; ++v) vlen[v] = static_cast<long>(vertices[v].sequence.size());

    std::vector<std::map<uint64_t, uint32_t> > G(n_states);           // ordered: successors ascending
    std::vector<uint32_t> topo;
    for (uint32_t i = 0; i < arcs.size(); ++i) if (arcs[i].reads >= min_reads) topo.push_back(i);
    for (uint32_t i : topo) {
        const Arc &a = arcs[i];
        G[a.from][a.to] = i;
        G[a.to ^ 1ULL][a.from ^ 1ULL] = i;
    }
    auto remove_arc = [&](uint64_t s, uint64_t t) { G[s].erase(t); G[t ^ 1ULL].erase(s ^ 1ULL); };
    auto arc_of = [&](uint64_t s, uint64_t t) -> long {
        auto it = G[s].find(t); return it == G[s].end() ? -1 : static_cast<long>(it->second);
    };
    auto preds = [&](uint64_t t) {
        std::vector<uint64_t> p;
        for (const auto &e : G[t ^ 1ULL]) p.push_back(e.first ^ 1ULL);
        std::sort(p.begin(), p.end());
        return p;
    };

    // skip arcs, detected on the full topology graph and removed together
    std::vector<uint32_t> skips;
    std::vector<uint8_t> skip_flags(topo.size(), 0);
    WorkProgress skip_progress("lossless_skip", topo.size(), threads);
    parallel_work(topo.size(), threads, [&](size_t ti) {
        const uint32_t i = topo[ti];
        const uint64_t s = arcs[i].from, t = arcs[i].to;
        // through landmarks other than s and t only: a way back into s or t (a tandem's self-loop, a hairpin)
        // skips nothing
        auto own = [&](uint64_t x) { return (x >> 1) == (s >> 1) || (x >> 1) == (t >> 1); };
        // the way round must carry the reads the arc would lose: every step along an arc with >= SKIP_JOIN x its reads
        const double need = SKIP_JOIN * arcs[i].reads;
        auto heavy_enough = [&](uint32_t ai) { return static_cast<double>(arcs[ai].reads) >= need; };
        std::unordered_set<uint64_t> seen;
        std::vector<uint64_t> frontier;
        for (const auto &e : G[s]) if (!own(e.first) && heavy_enough(e.second)) { seen.insert(e.first); frontier.push_back(e.first); }
        bool found = false;
        for (int depth = 1; depth < SKIP_DEPTH && !found; ++depth) {
            for (uint64_t x : frontier) {
                auto it = G[x].find(t);
                if (it != G[x].end() && heavy_enough(it->second)) { found = true; break; }
            }
            if (found) break;
            std::vector<uint64_t> nxt;
            for (uint64_t x : frontier)
                for (const auto &e : G[x]) if (!own(e.first) && heavy_enough(e.second) && seen.insert(e.first).second) nxt.push_back(e.first);
            if (nxt.empty()) break;
            std::sort(nxt.begin(), nxt.end());
            frontier.swap(nxt);
        }
        skip_flags[ti] = found;
        skip_progress.advance();
    });
    for (size_t ti = 0; ti < topo.size(); ++ti) if (skip_flags[ti]) skips.push_back(topo[ti]);
    for (uint32_t i : skips) remove_arc(arcs[i].from, arcs[i].to);

    std::vector<uint8_t> label(V, 0);                                   // 1 tip, 2 orphan
    std::vector<std::vector<uint64_t> > nodes;
    std::vector<int64_t> where_node(n_states, -1);
    std::vector<uint8_t> where_or(n_states, 0);
    std::vector<long> lens;
    std::vector<std::set<uint64_t> > heads, tails;
    size_t n_tip = 0, n_bulge = 0, n_orphan = 0, n_invalid_coordinate_candidates = 0;
    // a popped weaker branch (reference.py simplify / rule 6): the fork state it leaves, its first state, the first
    // state of the node where it rejoins the heavier branch, and the heavier branch's states up to that node
    struct Bubble {
        uint64_t fork = 0, weak = 0, merge = 0;
        uint32_t weak_reads = 0, major_reads = 0, weak_arc = 0, major_arc = 0;
        long weak_reach_bp = 0, major_reach_bp = 0;
        long weak_span_bp = 0, major_span_bp = 0;
        std::vector<uint64_t> heavy, weak_path;
        bool carry_eligible = false;
        uint64_t carry_reads = 0, carry_spans = 0, changed_spans = 0;
    };
    std::vector<Bubble> bubbles;
    auto oriented_states = [&](uint64_t m) {                          // the states of oriented node m, in its direction
        std::vector<uint64_t> st = nodes[m >> 1];
        if (m & 1) { std::reverse(st.begin(), st.end()); for (auto &x : st) x ^= 1ULL; }
        return st;
    };
    auto oriented = [&](uint64_t st) { return static_cast<uint64_t>(where_node[st]) * 2 + where_or[st]; };
    while (true) {
        // compaction
        nodes.clear(); lens.clear();
        std::fill(where_node.begin(), where_node.end(), -1);
        std::vector<uint8_t> used(V, 0);
        auto chain = [&](uint64_t start) {
            std::vector<uint64_t> path; uint64_t cur = start;
            while (!used[cur >> 1]) {
                used[cur >> 1] = 1; path.push_back(cur);
                if (G[cur].size() != 1) break;
                const uint64_t nxt = G[cur].begin()->first;
                if (preds(nxt).size() != 1 || used[nxt >> 1]) break;
                cur = nxt;
            }
            return path;
        };
        for (uint64_t s = 0; s < n_states; ++s) {
            if (label[s >> 1] || used[s >> 1]) continue;
            const std::vector<uint64_t> p = preds(s);
            if (p.size() != 1 || G[p[0]].size() != 1) nodes.push_back(chain(s));
        }
        for (uint64_t s = 0; s < n_states; ++s)
            if (!label[s >> 1] && !used[s >> 1]) nodes.push_back(chain(s));
        for (size_t i = 0; i < nodes.size(); ++i)
            for (uint64_t st : nodes[i]) {
                where_node[st] = static_cast<int64_t>(i); where_or[st] = 0;
                where_node[st ^ 1ULL] = static_cast<int64_t>(i); where_or[st ^ 1ULL] = 1;
            }
        for (const auto &p : nodes) {
            long L = vlen[p[0] >> 1];
            for (size_t k = 0; k + 1 < p.size(); ++k) {
                const Arc &a = arcs[arc_of(p[k], p[k + 1])];
                L += vlen[p[k + 1] >> 1] + static_cast<long>(a.gap_forward) - static_cast<long>(a.overlap_forward);
            }
            lens.push_back(L);
        }
        std::vector<double> inner(nodes.size(), 1e300);                  // fewest reads on an arc inside each node
        for (size_t i = 0; i < nodes.size(); ++i)
            for (size_t k = 0; k + 1 < nodes[i].size(); ++k)
                inner[i] = std::min(inner[i], static_cast<double>(arcs[arc_of(nodes[i][k], nodes[i][k + 1])].reads));
        heads.assign(nodes.size(), {}); tails.assign(nodes.size(), {});
        for (size_t i = 0; i < nodes.size(); ++i) {
            for (const auto &e : G[nodes[i].back()]) tails[i].insert(oriented(e.first));
            for (uint64_t x : preds(nodes[i].front())) heads[i].insert(oriented(x));
        }
        struct Out { uint64_t to; uint32_t reads; uint64_t tail, head; };
        std::vector<std::vector<Out> > outl(nodes.size() * 2);
        for (size_t i = 0; i < nodes.size(); ++i)
            for (int o = 0; o < 2; ++o) {
                const uint64_t tail = o == 0 ? nodes[i].back() : (nodes[i].front() ^ 1ULL);
                for (const auto &e : G[tail]) outl[i * 2 + o].push_back(Out{oriented(e.first), arcs[e.second].reads, tail, e.first});
            }
        auto drop_node = [&](const std::vector<uint64_t> &p, uint8_t tag) {
            for (uint64_t st : p) {
                label[st >> 1] = tag;
                std::vector<uint64_t> sx; for (const auto &e : G[st]) sx.push_back(e.first);
                for (uint64_t x : sx) remove_arc(st, x);
                for (uint64_t x : preds(st)) remove_arc(x, st);
            }
        };
        bool changed = false;
        for (size_t i = 0; i < nodes.size(); ++i) {                       // tips
            const auto &h = heads[i], &t = tails[i];
            if (lens[i] > TIP_BP || h.empty() == t.empty()) continue;
            const auto &attach = h.empty() ? t : h;
            if (attach.size() != 1) continue;
            const uint64_t jo = *attach.begin();
            const uint64_t side = h.empty() ? (jo ^ 1ULL) : jo;
            if (outl[side].size() >= 2) { drop_node(nodes[i], 1); ++n_tip; changed = true; }
        }
        if (changed) continue;
        // Exact signed offsets on the final selected predecessor tree. The bounded
        // search above keeps nonnegative weights; those weights are not path lengths.
        auto selected_offsets = [&](uint64_t start, const std::unordered_map<uint64_t, uint64_t> &prev,
                                    const std::unordered_map<uint64_t, long> &steps) {
            std::unordered_map<uint64_t, long> offsets; offsets[start] = 0;
            for (const auto &item : prev) {
                uint64_t at = item.first;
                std::vector<uint64_t> path;
                while (!offsets.count(at)) { path.push_back(at); at = prev.at(at); }
                for (auto it = path.rbegin(); it != path.rend(); ++it)
                    offsets[*it] = offsets.at(prev.at(*it)) + steps.at(*it);
            }
            return offsets;
        };
        // Speculate against one immutable snapshot, then commit in original end order.
        // A previous deletion that touches any queried adjacency invalidates that
        // speculation: recompute it against the current graph before committing.
        // Each fork simulates its own deletions, retaining the legacy within-fork order.
        struct ForkResult {
            std::vector<Bubble> events;
            std::unordered_set<uint64_t> dependencies;
            size_t invalid_coordinates = 0;
        };
        auto evaluate_fork = [&](uint64_t end) {
            ForkResult result;
            std::unordered_set<uint32_t> local_removed;
            auto lookup_arc = [&](uint64_t s, uint64_t t) -> long {
                if (threads > 1) result.dependencies.insert(s);
                const long ai = arc_of(s, t);
                return ai < 0 || local_removed.count(static_cast<uint32_t>(ai)) ? -1 : ai;
            };
            // bp to the START of reachable nodes, along arcs with >= min_reads reads; prev (if given): the node each was reached from
            auto reach = [&](uint64_t start, uint64_t avoid, double min_reads, std::unordered_map<uint64_t, uint64_t> *prev,
                             std::unordered_map<uint64_t, long> *steps) {
                std::unordered_map<uint64_t, long> dist; dist[start] = 0;
                typedef std::pair<long, uint64_t> QE;
                std::priority_queue<QE, std::vector<QE>, std::greater<QE> > pq; pq.push(QE(0, start));
                while (!pq.empty()) {
                    const QE top = pq.top(); pq.pop();
                    if (top.first > dist[top.second]) continue;
                    if (inner[top.second >> 1] < min_reads) continue;               // the reads do not get through this node
                    for (const Out &e : outl[top.second]) {
                        const long ai = lookup_arc(e.tail, e.head);
                        if (ai < 0 || static_cast<double>(e.reads) < min_reads) continue;
                        // step >= 0: a node shorter than its overlap (a palindromic repeat linked to its own reverse)
                        // would make a negative cycle and the search would never end (reference.py reach)
                        const long step = lens[top.second >> 1] - static_cast<long>(arcs[ai].overlap_forward) + static_cast<long>(arcs[ai].gap_forward);
                        const long nd = top.first + std::max(0L, step);
                        auto it = dist.find(e.to);
                        if (it == dist.end() && dist.size() >= REACH_NODES) continue;   // a tangle, not a bubble
                        if ((e.to >> 1) != avoid && nd <= BULGE_REACH && (it == dist.end() || nd < it->second)) {
                            dist[e.to] = nd;
                            if (prev) (*prev)[e.to] = top.second;
                            if (steps) (*steps)[e.to] = step;
                            pq.push(QE(nd, e.to));
                        }
                    }
                }
                return dist;
            };
            // a branch back into its own node (a tandem's self-loop, an inverted repeat's hairpin) is no bubble
            // branch, paths never go back through it, and two branches into one node are an inverted repeat
            std::vector<Out> nb;
            for (const Out &e : outl[end]) if ((e.to >> 1) != (end >> 1) && lookup_arc(e.tail, e.head) >= 0) nb.push_back(e);
            if (nb.size() < 2) return result;
            std::stable_sort(nb.begin(), nb.end(), [](const Out &x, const Out &y) {
                return x.reads != y.reads ? x.reads > y.reads : x.to < y.to; });
            std::unordered_map<uint64_t, uint64_t> prev_m;
            std::unordered_map<uint64_t, long> steps_m;
            const auto dm = reach(nb[0].to, end >> 1, BULGE_JOIN * nb[0].reads, &prev_m, &steps_m);
            const auto signed_m = selected_offsets(nb[0].to, prev_m, steps_m);
            const Arc &first_m = arcs[lookup_arc(nb[0].tail, nb[0].head)];
            const long prefix_m = vlen[nb[0].tail >> 1] + static_cast<long>(first_m.gap_forward) - static_cast<long>(first_m.overlap_forward);
            for (size_t k = 1; k < nb.size(); ++k) {
                if (lookup_arc(nb[k].tail, nb[k].head) < 0 || (nb[k].to >> 1) == (nb[0].to >> 1)) continue;
                std::unordered_map<uint64_t, uint64_t> prev_b;
                std::unordered_map<uint64_t, long> steps_b;
                const auto db = reach(nb[k].to, end >> 1, BULGE_JOIN * nb[k].reads, &prev_b, &steps_b);
                const auto signed_b = selected_offsets(nb[k].to, prev_b, steps_b);
                const Arc &first_b = arcs[lookup_arc(nb[k].tail, nb[k].head)];
                const long prefix_b = vlen[nb[k].tail >> 1] + static_cast<long>(first_b.gap_forward) - static_cast<long>(first_b.overlap_forward);
                bool ok = false; long best_d = 0; uint64_t best_m = 0;         // the nearest rejoin (ties: node order)
                long best_weak_span = 0, best_major_span = 0;
                for (const auto &e : db) {
                    auto it = dm.find(e.first);
                    if (it == dm.end()) continue;
                    const uint64_t merge = (e.first & 1) ? (nodes[e.first >> 1].back() ^ 1ULL) : nodes[e.first >> 1].front();
                    const long weak_span = prefix_b + signed_b.at(e.first) + vlen[merge >> 1];
                    const long major_span = prefix_m + signed_m.at(e.first) + vlen[merge >> 1];
                    if (weak_span <= 0 || major_span <= 0) { ++result.invalid_coordinates; continue; }
                    if (std::labs(weak_span - major_span) > BULGE_DIFF) continue;
                    if (!ok || e.second < best_d || (e.second == best_d && e.first < best_m)) {
                        best_d = e.second; best_m = e.first; best_weak_span = weak_span; best_major_span = major_span;
                    }
                    ok = true;
                }
                if (ok) {
                    Bubble b; b.fork = nb[k].tail; b.weak = nb[k].head; b.weak_reads = nb[k].reads; b.major_reads = nb[0].reads;
                    b.merge = oriented_states(best_m).front();
                    b.weak_arc = static_cast<uint32_t>(lookup_arc(nb[k].tail, nb[k].head));
                    b.major_arc = static_cast<uint32_t>(lookup_arc(nb[0].tail, nb[0].head));
                    b.weak_reach_bp = best_d; b.major_reach_bp = dm.at(best_m);
                    b.weak_span_bp = best_weak_span; b.major_span_bp = best_major_span;
                    std::vector<uint64_t> path;
                    for (uint64_t x = best_m; x != nb[0].to; ) { x = prev_m.at(x); path.push_back(x); }
                    for (auto it = path.rbegin(); it != path.rend(); ++it) {
                        const std::vector<uint64_t> st = oriented_states(*it);
                        b.heavy.insert(b.heavy.end(), st.begin(), st.end());
                    }
                    path.clear();
                    for (uint64_t x = best_m; x != nb[k].to; ) { x = prev_b.at(x); path.push_back(x); }
                    for (auto it = path.rbegin(); it != path.rend(); ++it) {
                        const std::vector<uint64_t> st = oriented_states(*it);
                        b.weak_path.insert(b.weak_path.end(), st.begin(), st.end());
                    }
                    local_removed.insert(b.weak_arc);
                    result.events.push_back(std::move(b));
                }
            }
            return result;
        };
        std::vector<uint64_t> forks;
        for (uint64_t end = 0; end < outl.size(); ++end) {
            size_t branches = 0;
            for (const Out &e : outl[end]) branches += (e.to >> 1) != (end >> 1);
            if (branches >= 2) forks.push_back(end);
        }
        WorkProgress bubble_progress("lossless_bulges", forks.size(), threads);
        const size_t batch_size = std::max(1, threads) * (threads > 1 ? 2 : 1);
        for (size_t first = 0; first < forks.size(); first += batch_size) {
            const size_t count = std::min(batch_size, forks.size() - first);
            std::vector<ForkResult> results(count);
            parallel_work(count, threads, [&](size_t i) { results[i] = evaluate_fork(forks[first + i]); });
            std::unordered_set<uint64_t> changed_adjacencies;
            for (size_t i = 0; i < count; ++i) {
                bool invalidated = false;
                for (uint64_t st : changed_adjacencies)
                    if (results[i].dependencies.count(st)) { invalidated = true; break; }
                if (invalidated) results[i] = evaluate_fork(forks[first + i]);
                n_invalid_coordinate_candidates += results[i].invalid_coordinates;
                for (Bubble &event : results[i].events) {
                    const Arc &arc = arcs[event.weak_arc];
                    remove_arc(arc.from, arc.to);
                    changed_adjacencies.insert(arc.from);
                    changed_adjacencies.insert(arc.to ^ 1ULL);
                    bubbles.push_back(std::move(event));
                    ++n_bulge; changed = true;
                }
                bubble_progress.advance();
            }
        }
        if (changed) continue;
        for (size_t i = 0; i < nodes.size(); ++i)                          // orphans
            if (heads[i].empty() && tails[i].empty() && lens[i] <= TIP_BP) { drop_node(nodes[i], 2); ++n_orphan; changed = true; }
        if (!changed) break;
    }

    // read node paths (reference.py rule 5): landmark dropouts filled by the shortest graph path within
    // FILL_LIMIT bp; a read passes from one node into the next only if it leaves within FILL_LIMIT bp of the
    // exit end and enters within FILL_LIMIT bp of the entry end, and moves forward by <= FILL_LIMIT bp per
    // state inside a node; otherwise the path breaks (BREAK, written as '|')
    auto succ_node = [&](uint64_t m) {
        std::vector<uint64_t> r;
        if ((m & 1) == 0) r.assign(tails[m >> 1].begin(), tails[m >> 1].end());
        else for (uint64_t x : heads[m >> 1]) r.push_back(x ^ 1ULL);
        std::sort(r.begin(), r.end());
        return r;
    };
    std::vector<size_t> where_idx(n_states, 0);
    std::vector<std::vector<std::pair<long, long> > > spans(nodes.size());
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto &p = nodes[i];
        long pos = vlen[p[0] >> 1];
        spans[i].push_back(std::make_pair(0L, pos));
        for (size_t k = 0; k + 1 < p.size(); ++k) {
            const Arc &a = arcs[arc_of(p[k], p[k + 1])];
            const long st = pos + static_cast<long>(a.gap_forward) - static_cast<long>(a.overlap_forward);
            pos = st + vlen[p[k + 1] >> 1];
            spans[i].push_back(std::make_pair(st, pos));
        }
        for (size_t k = 0; k < p.size(); ++k) { where_idx[p[k]] = k; where_idx[p[k] ^ 1ULL] = k; }
    }
    // nodes strictly between cur and nxt, false if not joined within FILL_LIMIT bp
    auto fill_between = [&](uint64_t cur, uint64_t nxt, std::vector<uint64_t> &mid) {
        mid.clear();
        const std::vector<uint64_t> sc = succ_node(cur);
        if (std::binary_search(sc.begin(), sc.end(), nxt)) return true;
        if (nxt == cur) return false;                                  // re-entering the node: only by a direct link
        std::unordered_map<uint64_t, long> dist; std::unordered_map<uint64_t, uint64_t> prev;
        dist[cur] = 0;
        typedef std::pair<long, uint64_t> QE;
        std::priority_queue<QE, std::vector<QE>, std::greater<QE> > pq; pq.push(QE(0, cur));
        bool found = false;
        while (!pq.empty()) {
            const QE top = pq.top(); pq.pop();
            if (top.first > dist[top.second]) continue;
            if (top.second == nxt) { found = true; break; }
            for (uint64_t y : succ_node(top.second)) {
                const long nd = top.first + (y != nxt ? lens[y >> 1] : 0);
                auto it = dist.find(y);
                if (nd <= FILL_LIMIT && (it == dist.end() || nd < it->second)) { dist[y] = nd; prev[y] = top.second; pq.push(QE(nd, y)); }
            }
        }
        if (!found) return false;
        for (uint64_t x = prev[nxt]; x != cur; x = prev[x]) mid.push_back(x);
        std::reverse(mid.begin(), mid.end());
        return true;
    };
    // rule 5 on a run of landmark states [b, e): its node path, BREAK where the read breaks (reference.py read_path)
    const uint64_t BREAK = ~0ULL;
    auto rule5 = [&](const uint64_t *b, const uint64_t *e_, std::vector<uint64_t> &filled) {
        filled.clear();
        std::vector<uint64_t> mid;
        bool have = false; uint64_t cur = 0; long last_s = 0, last_e = 0;
        for (const uint64_t *p = b; p != e_; ++p) {
            const uint64_t st = *p;
            if (where_node[st] < 0) continue;
            const uint64_t m = oriented(st);
            const size_t i = static_cast<size_t>(where_node[st]);
            long s = spans[i][where_idx[st]].first, e = spans[i][where_idx[st]].second;
            if (where_or[st]) { const long s2 = lens[i] - e; e = lens[i] - s; s = s2; }
            if (have && cur == m && last_s <= s && s <= last_e + FILL_LIMIT) { last_s = s; last_e = e; continue; }
            if (have) {
                const bool ok = lens[cur >> 1] - last_e <= FILL_LIMIT && s <= FILL_LIMIT && fill_between(cur, m, mid);
                if (ok) filled.insert(filled.end(), mid.begin(), mid.end());
                else filled.push_back(BREAK);
            }
            filled.push_back(m);
            have = true; cur = m; last_s = s; last_e = e;
        }
    };
    // rule 6 (reference.py carry_index / carry): a stretch of a read's states that leaves a bubble's fork by its
    // popped weaker branch and reaches that bubble's rejoin within BULGE_REACH bp of landmarks, holding neither
    // anchor, is replaced by the heavier branch's states (the other way round: by their reverse); else left as it is
    std::unordered_map<uint64_t, std::vector<size_t> > carry_fwd, carry_rev;    // pop_key(fork, weak) / merge^1 -> bubbles
    auto pair_key = [&](uint64_t a, uint64_t b) { return a * static_cast<uint64_t>(n_states) + b; };
    for (size_t bi = 0; bi < bubbles.size(); ++bi) {
        const Bubble &b = bubbles[bi];
        std::vector<uint64_t> chain; chain.push_back(b.fork);
        chain.insert(chain.end(), b.heavy.begin(), b.heavy.end()); chain.push_back(b.merge);
        bool live = true;
        for (uint64_t x : chain) live = live && where_node[x] >= 0;
        for (size_t k = 0; live && k + 1 < chain.size(); ++k) live = arc_of(chain[k], chain[k + 1]) >= 0;
        if (!live) continue;
        // the fork's node only as the chain's leading run, the merge's only as its trailing run (same direction, moving
        // forward); every other node: one way in and one way out
        auto on = [&](uint64_t a, uint64_t b2) {                        // b2 follows a on the same node, forward
            if (where_node[a] != where_node[b2] || where_or[a] != where_or[b2]) return false;
            return where_or[a] == 0 ? where_idx[b2] > where_idx[a] : where_idx[b2] < where_idx[a];
        };
        const size_t n = chain.size();
        size_t k = 1;
        while (k < n && on(chain[k - 1], chain[k])) ++k;
        size_t e = n - 1;
        while (e > k && on(chain[e - 1], chain[e])) --e;
        const int64_t fn = where_node[b.fork], mn = where_node[b.merge];
        if (fn == mn && k < n) continue;                                 // fork and merge on one node: one forward run only
        for (size_t q = k; q < e && live; ++q) {
            const int64_t xn = where_node[chain[q]];
            if (xn == fn || xn == mn || heads[xn].size() != 1 || tails[xn].size() != 1) live = false;
        }
        if (!live) continue;
        carry_fwd[pair_key(b.fork, b.weak)].push_back(bi);
        carry_rev[b.merge ^ 1ULL].push_back(bi);
        bubbles[bi].carry_eligible = true;
    }
    const std::string carry_path = out + "bubble_carries.tsv", carry_tmp = carry_path + ".tmp";
    std::ofstream carry_log(carry_tmp.c_str());
    carry_log << "event_id\tread\tdirection\tstart\tend\tchanged\n";
    struct Cand { size_t i, j, bubble; bool reverse; std::vector<uint64_t> rep; };
    auto carry = [&](const std::vector<uint64_t> &st, std::vector<uint64_t> &res, const std::string &read) {
        const size_t n = st.size();
        std::vector<Cand> cands;
        for (size_t i = 0; i + 1 < n; ++i) {
            auto f = carry_fwd.find(pair_key(st[i], st[i + 1]));
            if (f == carry_fwd.end()) continue;
            for (size_t bi : f->second) {
                const Bubble &b = bubbles[bi];
                auto anchor = [&](uint64_t x) { return x == b.fork || x == (b.fork ^ 1ULL) || x == b.merge || x == (b.merge ^ 1ULL); };
                long bp = 0; size_t j = i + 1;
                while (j < n && !anchor(st[j]) && bp <= BULGE_REACH) { bp += vlen[st[j] >> 1]; ++j; }
                if (j < n && st[j] == b.merge && bp <= BULGE_REACH) {
                    Cand c; c.i = i; c.j = j; c.bubble = bi; c.reverse = false; c.rep.push_back(st[i]);
                    c.rep.insert(c.rep.end(), b.heavy.begin(), b.heavy.end()); c.rep.push_back(st[j]);
                    cands.push_back(c);
                }
            }
        }
        for (size_t i = 0; i + 1 < n; ++i) {
            auto r = carry_rev.find(st[i]);
            if (r == carry_rev.end()) continue;
            for (size_t bi : r->second) {
                const Bubble &b = bubbles[bi];
                auto anchor = [&](uint64_t x) { return x == b.fork || x == (b.fork ^ 1ULL) || x == b.merge || x == (b.merge ^ 1ULL); };
                auto exit_at = [&](size_t j) { return st[j] == (b.weak ^ 1ULL) && st[j + 1] == (b.fork ^ 1ULL); };
                long bp = 0; size_t j = b.weak == b.merge ? i : i + 1;        // a weaker branch of no landmark of its own
                while (j + 1 < n && !exit_at(j) && !anchor(st[j]) && bp <= BULGE_REACH) { bp += vlen[st[j] >> 1]; ++j; }
                if (j + 1 < n && exit_at(j) && bp + (j > i ? vlen[st[j] >> 1] : 0) <= BULGE_REACH) {
                    Cand c; c.i = i; c.j = j + 1; c.bubble = bi; c.reverse = true; c.rep.push_back(st[i]);
                    for (auto it = b.heavy.rbegin(); it != b.heavy.rend(); ++it) c.rep.push_back(*it ^ 1ULL);
                    c.rep.push_back(st[j + 1]);
                    cands.push_back(c);
                }
            }
        }
        // a candidate whose stretch holds a landmark on a junction (ways in and out, more than one on some side) is
        // dropped: replacing it would delete a passage the read made (a dead-end stub left by a popped branch is none)
        // (a landmark on one, or one the stretch's own rule-5 walk fills in between observed landmarks)
        auto junction = [&](int64_t xn) {
            const size_t h = heads[xn].size(), t2 = tails[xn].size();
            return h && t2 && (h > 1 || t2 > 1);
        };
        std::vector<uint64_t> walk;
        cands.erase(std::remove_if(cands.begin(), cands.end(), [&](const Cand &c) {
            for (size_t q = c.i + 1; q < c.j; ++q)
                if (where_node[st[q]] >= 0 && junction(where_node[st[q]])) return true;
            rule5(st.data() + c.i, st.data() + c.j + 1, walk);
            std::vector<uint64_t> nodes_on;
            for (uint64_t m : walk) if (m != BREAK) nodes_on.push_back(m);
            for (size_t q = 1; q + 1 < nodes_on.size(); ++q)
                if (junction(static_cast<int64_t>(nodes_on[q] >> 1))) return true;
            return false; }), cands.end());
        // a candidate nested in another is dropped (the outer holds it); two that cross, or share a stretch, both go
        auto inside = [](const Cand &c, const Cand &d) { return d.i <= c.i && c.j <= d.j && !(d.i == c.i && d.j == c.j); };
        std::vector<const Cand *> keep;
        for (size_t a = 0; a < cands.size(); ++a) {
            bool alone = true;
            for (size_t b2 = 0; b2 < cands.size() && alone; ++b2) {
                if (b2 == a) continue;
                const Cand &c = cands[a], &d = cands[b2];
                const bool cross = d.i < c.j && c.i < d.j && !inside(c, d) && !inside(d, c);
                if (inside(c, d) || cross) alone = false;
            }
            if (alone) keep.push_back(&cands[a]);
        }
        std::sort(keep.begin(), keep.end(), [](const Cand *x, const Cand *y) {
            return x->i != y->i ? x->i < y->i : (x->j != y->j ? x->j < y->j : x->rep < y->rep); });
        res.clear();
        size_t pos = 0;
        std::set<size_t> carried_events;
        for (const Cand *c : keep) {
            const bool changed = c->rep.size() != c->j + 1 - c->i ||
                !std::equal(c->rep.begin(), c->rep.end(), st.begin() + c->i);
            Bubble &b = bubbles[c->bubble];
            ++b.carry_spans; b.changed_spans += changed;
            if (carried_events.insert(c->bubble).second) ++b.carry_reads;
            carry_log << 'b' << c->bubble << '\t' << read << '\t' << (c->reverse ? '-' : '+')
                      << '\t' << c->i << '\t' << c->j + 1 << '\t' << int(changed) << '\n';
            if (c->i >= pos) {
                res.insert(res.end(), st.begin() + pos, st.begin() + c->i);
                res.insert(res.end(), c->rep.begin(), c->rep.end());
            } else {                                                      // starts on the previous stretch's last state
                res.insert(res.end(), c->rep.begin() + 1, c->rep.end());
            }
            pos = c->j + 1;
        }
        res.insert(res.end(), st.begin() + pos, st.end());
    };
    std::vector<uint32_t> visits(nodes.size(), 0);
    {
        const std::string path = out + "read_nodes.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "read\tpath\n";
        std::vector<uint64_t> carried, filled;
        for (size_t ri = 0; ri < read_states.size(); ++ri) {
            carry(read_states[ri], carried, read_names[ri]);
            rule5(carried.data(), carried.data() + carried.size(), filled);
            std::vector<uint64_t> uniq;
            for (uint64_t m : filled) if (m != BREAK) uniq.push_back(m >> 1);
            std::sort(uniq.begin(), uniq.end()); uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
            for (uint64_t n : uniq) ++visits[n];
            t << read_names[ri] << '\t';
            if (filled.empty()) t << '.';
            for (size_t k = 0; k < filled.size(); ++k) {
                if (filled[k] == BREAK) { t << '|'; continue; }
                if (k && filled[k - 1] != BREAK) t << ',';
                t << 'u' << (filled[k] >> 1) << ((filled[k] & 1) ? '-' : '+');
            }
            t << '\n';
        }
        commit_output(t, tmp, path);
    }
    commit_output(carry_log, carry_tmp, carry_path);
    {
        const std::string path = out + "bubble_events.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "event_id\tfork\tweak\tmerge\tweak_arc\tmajor_arc\tweak_reads\tmajor_reads"
          << "\tweak_reach_bp\tmajor_reach_bp\tweak_span_bp\tmajor_span_bp\tweak_path\tmajor_path\tcarry_eligible\tcarry_reads\tcarry_spans\tchanged_spans\n";
        auto write_path = [&](const Bubble &b, const std::vector<uint64_t> &inner) {
            t << b.fork;
            for (uint64_t st : inner) t << ',' << st;
            t << ',' << b.merge;
        };
        for (size_t bi = 0; bi < bubbles.size(); ++bi) {
            const Bubble &b = bubbles[bi];
            t << 'b' << bi << '\t' << b.fork << '\t' << b.weak << '\t' << b.merge
              << "\ta" << b.weak_arc << "\ta" << b.major_arc << '\t' << b.weak_reads << '\t' << b.major_reads
              << '\t' << b.weak_reach_bp << '\t' << b.major_reach_bp << '\t' << b.weak_span_bp << '\t' << b.major_span_bp << '\t';
            write_path(b, b.weak_path); t << '\t'; write_path(b, b.heavy);
            t << '\t' << int(b.carry_eligible) << '\t' << b.carry_reads << '\t' << b.carry_spans << '\t' << b.changed_spans << '\n';
        }
        commit_output(t, tmp, path);
    }
    // node_states.tsv, node sequences, GFA
    auto spell = [&](const std::vector<uint64_t> &p) {
        std::string seq = oriented_vertex_sequence(vertices[p[0] >> 1], p[0]);
        for (size_t k = 0; k + 1 < p.size(); ++k) {
            const Arc &a = arcs[arc_of(p[k], p[k + 1])];
            const bool fwd = a.from == p[k] && a.to == p[k + 1];
            seq += fwd ? a.extension_forward : a.extension_reverse;
        }
        return seq;
    };
    {
        const std::string path = out + "node_states.tsv", tmp = path + ".tmp";
        std::ofstream t(tmp.c_str());
        t << "node\tlength\tstates\n";
        for (size_t i = 0; i < nodes.size(); ++i) {
            t << 'u' << i << '\t' << lens[i] << '\t';
            for (size_t k = 0; k < nodes[i].size(); ++k) t << (k ? "," : "") << nodes[i][k];
            t << '\n';
        }
        commit_output(t, tmp, path);
    }
    {
        const std::string path = out + "graph.gfa", tmp = path + ".tmp";
        std::ofstream g(tmp.c_str());
        g << "H\tVN:Z:1.0\tPG:Z:mw-build-lossless\n";
        for (size_t i = 0; i < nodes.size(); ++i) {
            const std::string sq = spell(nodes[i]);
            g << "S\tu" << i << '\t' << sq << "\tLN:i:" << sq.size() << "\tNL:i:" << nodes[i].size()
              << "\tRV:i:" << visits[i] << '\n';
        }
        std::set<std::pair<uint64_t, uint64_t> > seen;
        for (size_t i = 0; i < nodes.size(); ++i)
            for (int o = 0; o < 2; ++o) {
                const uint64_t tail = o == 0 ? nodes[i].back() : (nodes[i].front() ^ 1ULL);
                for (const auto &e : G[tail]) {
                    const uint64_t a = i * 2 + o, b = oriented(e.first);
                    const std::pair<uint64_t, uint64_t> key(a, b), rkey(b ^ 1ULL, a ^ 1ULL);
                    if (seen.count(key) || seen.count(rkey)) continue;
                    seen.insert(key);
                    const Arc &arc = arcs[e.second];
                    const long ov = std::max(0L, static_cast<long>(arc.overlap_forward) - static_cast<long>(arc.gap_forward));
                    g << "L\tu" << (a >> 1) << '\t' << ((a & 1) ? '-' : '+') << "\tu" << (b >> 1) << '\t' << ((b & 1) ? '-' : '+')
                      << '\t' << ov << "M\tRC:i:" << arc.reads << '\n';
                }
            }
        commit_output(g, tmp, path);
    }
    {
        const std::string path = out + "summary.json", tmp = path + ".tmp";
        std::ofstream j(tmp.c_str());
        // QC: popped weaker branches of >= 50 reads and >= 20 % of the heavier (mt heterogeneity or recurrent errors)
        // loci (fork states, both strands as one) with a popped weaker branch of >= 50 reads and >= 20 % of the heavier
        std::set<uint64_t> loci; double max_share = 0;
        for (const Bubble &b : bubbles) {
            if (b.weak_reads < 50) continue;
            const double sh = static_cast<double>(b.weak_reads) / b.major_reads;
            if (sh >= 0.2) loci.insert(std::min<uint64_t>(b.fork, b.fork ^ 1ULL));
            if (sh > max_share) max_share = sh;
        }
        j << "{\n \"tip_nodes\": " << n_tip << ",\n \"bulge_arcs\": " << n_bulge
          << ",\n \"bubble_invalid_coordinate_candidates\": " << n_invalid_coordinate_candidates
          << ",\n \"bubble_loci_high_support\": " << loci.size() << ",\n \"bubble_max_share\": " << std::fixed << std::setprecision(3) << max_share
          << ",\n \"orphan_nodes\": " << n_orphan
          << ",\n \"arcs\": " << arcs.size() << ",\n \"topology_arcs\": " << topo.size() << ",\n \"skip_arcs\": " << skips.size()
          << ",\n \"nodes\": " << nodes.size() << ",\n \"min_reads\": " << min_reads << "\n}\n";
        commit_output(j, tmp, path);
    }
    std::cerr << "[mw-build lossless] nodes=" << nodes.size() << " skip=" << skips.size() << " tips=" << n_tip
              << " bulge_arcs=" << n_bulge << " orphans=" << n_orphan << '\n';
    return 0;
}

}  // namespace

int main(int argc, char **argv) {
    try {
        const Options opt = parse_options(argc, argv);
        if (opt.recruit) return recruit_reads(opt);
        if (!opt.thread_dir.empty()) return thread_reads(opt);
        std::filesystem::create_directories(opt.out_dir);
        const std::string out = opt.out_dir + (opt.out_dir.back() == '/' ? "" : "/");

        // ---- pass 0: validate read IDs, count reads, load ladder subsample --------------
        size_t n_total = 0;
        {
            FastaReader r(opt.reads); ReadRecord rec;
            std::unordered_set<std::string> read_ids;
            while (r.next(rec)) { check_read_id(rec.name, read_ids); ++n_total; }
        }
        if (n_total == 0) throw std::runtime_error("need at least one read");
        if (opt.k == 0 && n_total < 100)
            throw std::runtime_error("automatic k selection needs at least 100 reads; supply --k for a fixed-k build");
        int k = opt.k, s = opt.s;
        std::vector<LadderRow> ladder;
        if (k == 0) {
            const size_t n_sub = std::max(opt.ladder_min_reads, static_cast<size_t>(n_total * opt.ladder_fraction));
            std::vector<std::string> sub;
            if (opt.evidence_ledger) {
                // Stable bottom-k read-ID sampling, independent of FASTA order.
                typedef std::pair<std::pair<uint64_t, std::string>, std::string> Sample;
                std::priority_queue<Sample> selected;
                FastaReader r(opt.reads); ReadRecord rec;
                while (r.next(rec)) {
                    Sample item{{mix64(sequence_fingerprint(rec.name)), rec.name}, rec.sequence};
                    if (selected.size() < n_sub) selected.push(std::move(item));
                    else if (item.first < selected.top().first) {
                        selected.pop(); selected.push(std::move(item));
                    }
                }
                while (!selected.empty()) { sub.push_back(selected.top().second); selected.pop(); }
            } else {
                FastaReader r(opt.reads); ReadRecord rec;
                while (sub.size() < n_sub && r.next(rec)) sub.push_back(rec.sequence);
            }
            ladder = run_ladder(sub, opt.use_hpc);
            k = choose_k(ladder);
        }
        if (s == 0) s = s_for_k(k);
        const Extractor extractor(k, s, opt.use_hpc);

        // ---- pass 1: extract, count, cache ---------------------------------------------
        std::unordered_map<Key128, uint32_t, KeyHash> counts;    // landmark occurrences
        std::unordered_map<Key128, uint32_t, KeyHash> reads_of;  // distinct reads carrying it
        std::vector<CachedRead> cache; cache.reserve(n_total);
        uint64_t n_bases = 0, n_landmarks = 0;
        {
            FastaReader r(opt.reads); ReadRecord rec;
            std::vector<Key128> keys;
            std::unordered_set<std::string> read_ids;
            while (r.next(rec)) {
                check_read_id(rec.name, read_ids);
                n_bases += rec.sequence.size();
                std::vector<Landmark> lm = extractor.extract(rec.sequence);
                n_landmarks += lm.size();
                keys.clear();
                for (const Landmark &x : lm) { ++counts[x.key]; keys.push_back(x.key); }
                std::sort(keys.begin(), keys.end());
                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
                for (const Key128 &key : keys) ++reads_of[key];
                cache.push_back(CachedRead{rec.name, rec.sequence.size(), sequence_fingerprint(rec.sequence), std::move(lm)});
            }
        }
        const uint32_t peak = empirical_coverage_peak(counts);
        if (peak < 20) std::cerr << "[mw-build] warning: coverage peak " << peak << " is low; arc shares are unreliable\n";
        const size_t n_distinct = counts.size();

        // ---- vertices ------------------------------------------------------------------
        // a vertex needs min_count *independent* reads; one read with a tandem array is one read
        std::vector<Vertex> vertices;
        for (const auto &x : counts) {
            const uint32_t nr = reads_of[x.first];
            if (nr >= opt.min_count) vertices.push_back(Vertex{x.first, x.second, nr, ""});
        }
        std::sort(vertices.begin(), vertices.end(), [](const Vertex &x, const Vertex &y) { return x.key < y.key; });
        std::unordered_map<Key128, uint64_t, KeyHash> ids;
        ids.reserve(vertices.size() * 2 + 1);
        for (size_t i = 0; i < vertices.size(); ++i) ids[vertices[i].key] = i;
        counts.clear(); counts.rehash(0);
        reads_of.clear(); reads_of.rehash(0);

        // ---- pass 2: sequences, arcs, per-read state paths -----------------------------
        std::unordered_map<Pair64, Arc, PairHash> arc_map;
        std::vector<std::vector<uint64_t> > read_states(n_total);
        std::vector<std::vector<uint32_t> > read_rs(n_total), read_re(n_total);
        {
            FastaReader r(opt.reads); ReadRecord rec; size_t ri = 0;
            std::unique_ptr<OccurrenceLedger> ledger;
            if (opt.evidence_ledger) ledger.reset(new OccurrenceLedger(out, k, s, opt.use_hpc, opt.max_gap_factor));
            std::vector<Landmark> retained;
            std::unordered_set<Pair64, PairHash> seen_arcs;  // one read, one vote, expected O(1)
            while (r.next(rec)) {
                seen_arcs.clear();
                if (ri >= cache.size()) throw std::runtime_error("reads changed between passes");
                const CachedRead &c = cache[ri];
                if (c.name != rec.name || c.raw_length != rec.sequence.size() || c.raw_fingerprint != sequence_fingerprint(rec.sequence))
                    throw std::runtime_error("reads changed between passes");
                if (ledger) ledger->append(c, ids);
                retained.clear();
                for (const Landmark &x : c.landmarks) {
                    auto found = ids.find(x.key);
                    if (found == ids.end()) continue;
                    retained.push_back(x);
                    Vertex &v = vertices[found->second];
                    if (v.sequence.empty()) {
                        std::string seq = rec.sequence.substr(x.raw_start, x.raw_end - x.raw_start);
                        v.sequence = x.orientation ? reverse_complement(seq) : seq;
                    }
                    read_states[ri].push_back((found->second << 1) | x.orientation);
                    read_rs[ri].push_back(x.raw_start); read_re[ri].push_back(x.raw_end);
                }
                for (size_t i = 1; i < retained.size(); ++i) {
                    const Landmark &left = retained[i - 1], &right = retained[i];
                    if (right.hpos <= left.hpos ||
                        static_cast<uint64_t>(right.hpos - left.hpos) > static_cast<uint64_t>(k) * opt.max_gap_factor) continue;
                    const uint64_t from = (ids.find(left.key)->second << 1) | left.orientation;
                    const uint64_t to = (ids.find(right.key)->second << 1) | right.orientation;
                    bool forward = true;
                    const Pair64 key = canonical_arc(from, to, forward);
                    Arc &arc = arc_map[key];
                    if (arc.coverage == 0) { arc.from = key.a; arc.to = key.b; }
                    ++arc.coverage;
                    if (seen_arcs.insert(key).second) {
                        ++arc.reads;
                    }
                    if (arc.extension_forward.empty() && arc.extension_reverse.empty()) {
                        const uint32_t le = std::min<uint32_t>(left.raw_end, rec.sequence.size());
                        const uint32_t re = std::min<uint32_t>(right.raw_end, rec.sequence.size());
                        const uint32_t ls = std::min<uint32_t>(left.raw_start, rec.sequence.size());
                        const uint32_t rs = std::min<uint32_t>(right.raw_start, rec.sequence.size());
                        std::string ext_ab = re >= le ? rec.sequence.substr(le, re - le) : "";
                        std::string ext_rc = rs >= ls ? reverse_complement(rec.sequence.substr(ls, rs - ls)) : "";
                        const uint32_t ov = le > rs ? le - rs : 0;
                        const uint32_t gap = rs > le ? rs - le : 0;
                        arc.overlap_forward = ov; arc.gap_forward = gap;
                        if (forward) { arc.extension_forward = ext_ab; arc.extension_reverse = ext_rc; }
                        else { arc.extension_forward = ext_rc; arc.extension_reverse = ext_ab; }
                    }
                }
                ++ri;
            }
            if (ri != n_total) throw std::runtime_error("read count changed between passes");
            if (ledger) ledger->finish();
        }
        std::vector<std::string> read_names(n_total);
        for (size_t i = 0; i < n_total; ++i) read_names[i] = cache[i].name;
        cache.clear(); cache.shrink_to_fit();
        ids.clear(); ids.rehash(0);

        // ---- arcs: shares, backbone ----------------------------------------------------
        std::vector<Arc> arcs; arcs.reserve(arc_map.size());
        for (auto &e : arc_map) arcs.push_back(std::move(e.second));
        arc_map.clear();
        std::sort(arcs.begin(), arcs.end(), [](const Arc &x, const Arc &y) { return x.from < y.from || (x.from == y.from && x.to < y.to); });
        const size_t n_states = vertices.size() * 2;
        std::vector<uint64_t> out_total(n_states, 0), in_total(n_states, 0);
        std::vector<uint32_t> out_max(n_states, 0), in_max(n_states, 0);
        auto account = [&](uint64_t from, uint64_t to, uint32_t cov) {
            out_total[from] += cov; in_total[to] += cov;
            out_max[from] = std::max(out_max[from], cov); in_max[to] = std::max(in_max[to], cov);
        };
        for (const Arc &a : arcs) {
            account(a.from, a.to, a.reads);
            const uint64_t rf = a.to ^ 1ULL, rt = a.from ^ 1ULL;
            if (rf != a.from || rt != a.to) account(rf, rt, a.reads);
        }
        for (Arc &a : arcs) {
            a.f_out = static_cast<double>(a.reads) / out_total[a.from];
            a.f_in = static_cast<double>(a.reads) / in_total[a.to];
            a.backbone = a.reads == out_max[a.from] && a.reads == in_max[a.to] && a.f_out >= 0.5 && a.f_in >= 0.5;
        }

        // ---- adjacency (all arcs and backbone-only) ------------------------------------
        std::vector<std::vector<ArcRef> > out_all(n_states), in_all(n_states), out_bb(n_states), in_bb(n_states);
        for (size_t i = 0; i < arcs.size(); ++i) {
            const Arc &a = arcs[i];
            auto add = [&](uint64_t f, uint64_t t, bool fwd) {
                out_all[f].push_back(ArcRef{t, i, fwd}); in_all[t].push_back(ArcRef{f, i, fwd});
                if (a.backbone) { out_bb[f].push_back(ArcRef{t, i, fwd}); in_bb[t].push_back(ArcRef{f, i, fwd}); }
            };
            add(a.from, a.to, true);
            const uint64_t rf = a.to ^ 1ULL, rt = a.from ^ 1ULL;
            if (rf != a.from || rt != a.to) add(rf, rt, false);
        }
        auto by_to = [](const ArcRef &x, const ArcRef &y) { return x.to < y.to; };
        for (auto &v : out_all) std::sort(v.begin(), v.end(), by_to);
        for (auto &v : in_all) std::sort(v.begin(), v.end(), by_to);
        for (auto &v : out_bb) std::sort(v.begin(), v.end(), by_to);
        for (auto &v : in_bb) std::sort(v.begin(), v.end(), by_to);

        // ---- majority compression ------------------------------------------------------
        std::vector<uint8_t> used(vertices.size(), 0);
        std::vector<Unitig> unitigs;
        std::vector<uint32_t> pos_start(vertices.size(), 0), pos_end(vertices.size(), 0);
        auto build_path = [&](uint64_t start) {
            Unitig u; uint64_t current = start;
            while (!used[current >> 1]) {
                used[current >> 1] = 1; u.states.push_back(current);
                if (out_bb[current].size() != 1) break;
                const uint64_t next = out_bb[current][0].to;
                if (in_bb[next].size() != 1 || used[next >> 1]) break;
                current = next;
            }
            if (u.states.empty()) return;
            u.sequence = oriented_vertex_sequence(vertices[u.states[0] >> 1], u.states[0]);
            pos_start[u.states[0] >> 1] = 0; pos_end[u.states[0] >> 1] = u.sequence.size();
            double cov = vertices[u.states[0] >> 1].coverage;
            for (size_t j = 0; j + 1 < u.states.size(); ++j) {
                const uint64_t a = u.states[j], b = u.states[j + 1];
                const ArcRef *ref = nullptr;
                for (const ArcRef &x : out_bb[a]) if (x.to == b) { ref = &x; break; }
                if (!ref) throw std::runtime_error("internal unitig arc missing");
                Arc &arc = arcs[ref->arc_index];
                arc.internal = true;
                u.sequence += ref->forward ? arc.extension_forward : arc.extension_reverse;
                pos_end[b >> 1] = u.sequence.size();
                const size_t vl = vertices[b >> 1].sequence.size();
                pos_start[b >> 1] = u.sequence.size() > vl ? u.sequence.size() - vl : 0;
                cov += vertices[b >> 1].coverage;
            }
            u.coverage = cov / u.states.size();
            unitigs.push_back(std::move(u));
        };
        for (uint64_t state = 0; state < n_states; ++state) {
            if (used[state >> 1]) continue;
            bool start = in_bb[state].size() != 1;
            if (!start) start = out_bb[in_bb[state][0].to].size() != 1;
            if (start) build_path(state);
        }
        for (uint64_t state = 0; state < n_states; ++state) if (!used[state >> 1]) build_path(state);

        struct Placement { uint64_t uid = 0; char orientation = '+'; uint32_t rank = 0; };
        std::vector<Placement> placement(n_states);
        for (size_t uid = 0; uid < unitigs.size(); ++uid)
            for (size_t r = 0; r < unitigs[uid].states.size(); ++r) {
                const uint64_t st = unitigs[uid].states[r];
                placement[st] = Placement{uid, '+', static_cast<uint32_t>(r)};
                placement[st ^ 1ULL] = Placement{uid, '-', static_cast<uint32_t>(r)};
            }

        // ---- global depth D, side unitigs ---------------------------------------------
        double depth = peak;
        {
            std::vector<std::pair<double, size_t> > big;
            for (const Unitig &u : unitigs) if (u.sequence.size() >= 5000) big.push_back({u.coverage, u.sequence.size()});
            if (big.empty()) for (const Unitig &u : unitigs) big.push_back({u.coverage, u.sequence.size()});
            if (!big.empty()) {
                std::sort(big.begin(), big.end());
                size_t total = 0; for (auto &x : big) total += x.second;
                size_t acc = 0;
                for (auto &x : big) { acc += x.second; if (acc * 2 >= total) { depth = x.first; break; } }
            }
        }
        std::vector<uint8_t> touched_by_external_backbone(unitigs.size(), 0);
        for (const Arc &a : arcs) {
            if (a.internal || !a.backbone) continue;
            touched_by_external_backbone[placement[a.from].uid] = 1;
            touched_by_external_backbone[placement[a.to].uid] = 1;
        }
        std::vector<uint8_t> side(unitigs.size(), 0);
        for (size_t uid = 0; uid < unitigs.size(); ++uid)
            side[uid] = !touched_by_external_backbone[uid] && unitigs[uid].sequence.size() < 4 * static_cast<size_t>(k) && unitigs[uid].coverage < 0.5 * depth;

        // ---- grading, positions --------------------------------------------------------
        auto exit_pos = [&](uint64_t st) { return placement[st].orientation == '+' ? pos_end[st >> 1] : pos_start[st >> 1]; };
        auto entry_pos = [&](uint64_t st) { return placement[st].orientation == '+' ? pos_start[st >> 1] : pos_end[st >> 1]; };
        auto at_exit_end = [&](uint64_t st) {
            const Placement &p = placement[st]; const size_t n = unitigs[p.uid].states.size();
            return p.orientation == '+' ? p.rank + 1 == n : p.rank == 0;
        };
        auto at_entry_end = [&](uint64_t st) {
            const Placement &p = placement[st]; const size_t n = unitigs[p.uid].states.size();
            return p.orientation == '+' ? p.rank == 0 : p.rank + 1 == n;
        };
        std::map<std::string, size_t> grade_counts;
        for (Arc &a : arcs) {
            if (a.internal) a.grade = "internal";
            else if (a.backbone) a.grade = "backbone";
            else {
                const Placement &pa = placement[a.from], &pb = placement[a.to];
                // forward gap along the reading direction; consecutive landmarks overlap by
                // up to k, a missed landmark leaves a gap of a few spacings
                const long gap = pa.orientation == '+'
                    ? static_cast<long>(entry_pos(a.to)) - static_cast<long>(exit_pos(a.from))
                    : static_cast<long>(exit_pos(a.from)) - static_cast<long>(entry_pos(a.to));
                const bool forward_skip = pa.uid == pb.uid && pa.orientation == pb.orientation &&
                    gap >= -static_cast<long>(k) && gap <= 2000;
                if (forward_skip) a.grade = "skip";
                else if (side[pa.uid] || side[pb.uid]) a.grade = "variant";
                else a.grade = "structural";
            }
            ++grade_counts[a.grade];
        }

        // ---- outputs -------------------------------------------------------------------
        // graph.gfa
        {
            const std::string path = out + "graph.gfa", tmp = path + ".tmp";
            std::ofstream gfa(tmp.c_str());
            if (!gfa) throw std::runtime_error("cannot write " + path);
            gfa << "H\tVN:Z:1.0\tPG:Z:mw-build\n";
            for (size_t i = 0; i < unitigs.size(); ++i)
                gfa << "S\tn" << i << '\t' << unitigs[i].sequence << "\tLN:i:" << unitigs[i].sequence.size()
                    << "\tSC:f:" << unitigs[i].coverage << "\tNV:i:" << unitigs[i].states.size()
                    << "\tCP:f:" << unitigs[i].coverage / depth << "\tSD:i:" << int(side[i]) << '\n';
            for (const Arc &a : arcs) {
                if (a.internal || !at_exit_end(a.from) || !at_entry_end(a.to)) continue;
                const Placement &pa = placement[a.from], &pb = placement[a.to];
                const bool consistent = a.gap_forward == 0 && exact_oriented_overlap(
                    unitigs[pa.uid].sequence, pa.orientation, unitigs[pb.uid].sequence, pb.orientation, a.overlap_forward);
                const uint32_t ov = consistent ? a.overlap_forward : 0;
                std::ostringstream tags;
                tags << "\tRC:i:" << a.reads << "\tOC:i:" << a.coverage << "\tFO:f:" << a.f_out << "\tFI:f:" << a.f_in << "\tGR:Z:" << a.grade;
                gfa << "L\tn" << pa.uid << '\t' << pa.orientation << "\tn" << pb.uid << '\t' << pb.orientation << '\t' << ov << 'M' << tags.str() << '\n';
                const char ra = pb.orientation == '+' ? '-' : '+', rb = pa.orientation == '+' ? '-' : '+';
                if (pa.uid != pb.uid || pa.orientation != ra || pb.orientation != rb)
                    gfa << "L\tn" << pb.uid << '\t' << ra << "\tn" << pa.uid << '\t' << rb << '\t' << ov << 'M' << tags.str() << '\n';
            }
            commit_output(gfa, tmp, path);
        }
        // unitigs.fa
        {
            const std::string path = out + "unitigs.fa", tmp = path + ".tmp";
            std::ofstream fa(tmp.c_str());
            for (size_t i = 0; i < unitigs.size(); ++i) fa << ">n" << i << " LN=" << unitigs[i].sequence.size() << " SC=" << unitigs[i].coverage << '\n' << unitigs[i].sequence << '\n';
            commit_output(fa, tmp, path);
        }
        // arcs.tsv
        {
            const std::string path = out + "arcs.tsv", tmp = path + ".tmp";
            std::ofstream t(tmp.c_str());
            t << "arc_id\tfrom_unitig\tfrom_pos\tfrom_dir\tfrom_rank\tto_unitig\tto_pos\tto_dir\tto_rank\treads\tf_out\tf_in\tf_max\tgrade\tinternal\tfrom_cov\tto_cov\tocc\tov\tgap\text\n";
            for (size_t i = 0; i < arcs.size(); ++i) {
                const Arc &a = arcs[i]; const Placement &pa = placement[a.from], &pb = placement[a.to];
                t << "a" << i << "\tn" << pa.uid << '\t' << exit_pos(a.from) << '\t' << pa.orientation << '\t' << pa.rank
                  << "\tn" << pb.uid << '\t' << entry_pos(a.to) << '\t' << pb.orientation << '\t' << pb.rank
                  << '\t' << a.reads << '\t' << a.f_out << '\t' << a.f_in << '\t' << std::max(a.f_out, a.f_in)
                  << '\t' << a.grade << '\t' << int(a.internal)
                  << '\t' << vertices[a.from >> 1].coverage << '\t' << vertices[a.to >> 1].coverage
                  << '\t' << a.coverage << '\t' << a.overlap_forward << '\t' << a.gap_forward
                  << '\t' << (a.gap_forward > 0 && a.extension_forward.size() >= a.gap_forward ? a.extension_forward.substr(0, a.gap_forward) : std::string(".")) << '\n';
            }
            commit_output(t, tmp, path);
        }
        // unitig_landmarks.tsv
        {
            const std::string path = out + "unitig_landmarks.tsv", tmp = path + ".tmp";
            std::ofstream t(tmp.c_str());
            t << "unitig\trank\tvertex\tpos_start\tpos_end\tcount\treads\torient\tkey_a\tkey_b\tlength\n";
            for (size_t uid = 0; uid < unitigs.size(); ++uid)
                for (size_t r = 0; r < unitigs[uid].states.size(); ++r) {
                    const uint64_t st = unitigs[uid].states[r], v = st >> 1;
                    t << 'n' << uid << '\t' << r << '\t' << v << '\t' << pos_start[v] << '\t' << pos_end[v] << '\t'
                      << vertices[v].coverage << '\t' << vertices[v].reads << '\t' << (st & 1ULL) << '\t'
                      << vertices[v].key.a << '\t' << vertices[v].key.b << '\t' << vertices[v].sequence.size() << '\n';
                }
            commit_output(t, tmp, path);
        }
        // read_paths.tsv
        {
            const std::string path = out + "read_paths.tsv", tmp = path + ".tmp";
            std::ofstream t(tmp.c_str());
            t << "read\tpath\tread_coords\n";
            for (size_t ri = 0; ri < n_total; ++ri) {
                t << read_names[ri] << '\t';
                const std::vector<uint64_t> &st = read_states[ri];
                const std::vector<uint32_t> &crs = read_rs[ri], &cre = read_re[ri];
                if (st.empty()) { t << ".\t.\n"; continue; }
                std::ostringstream runs, coords; bool first = true;
                size_t i = 0;
                while (i < st.size()) {
                    const Placement &p = placement[st[i]];
                    size_t j = i;
                    while (j + 1 < st.size()) {
                        const Placement &q = placement[st[j + 1]];
                        if (q.uid != p.uid || q.orientation != p.orientation) break;
                        // a run must advance monotonically along the unitig by at most the
                        // skip window; a wrap-around or a long jump is a new run
                        const uint64_t cur = st[j] >> 1, nxt = st[j + 1] >> 1;
                        bool contiguous;
                        if (p.orientation == '+')
                            contiguous = q.rank > placement[st[j]].rank &&
                                pos_start[nxt] <= pos_end[cur] + 2000;
                        else
                            contiguous = q.rank < placement[st[j]].rank &&
                                pos_end[nxt] + 2000 >= pos_start[cur];
                        if (!contiguous) break;
                        ++j;
                    }
                    if (!first) { runs << ';'; coords << ';'; }
                    runs << 'n' << p.uid << p.orientation << ':';
                    coords << 'n' << p.uid << p.orientation << ':';
                    // explicit rank ranges: consecutive ranks merge, any missed landmark
                    // (error) or short jump (deletion) opens a new range, so a consumer can
                    // tell which nodes the read really carried landmarks in; read_coords
                    // gives each range's raw read interval (first landmark start, last end)
                    {
                        const int dir = p.orientation == '+' ? 1 : -1;
                        uint32_t ra = placement[st[i]].rank, rb = ra;
                        bool first_range = true; size_t qa = i;
                        for (size_t q = i + 1; q <= j; ++q) {
                            const uint32_t rq = placement[st[q]].rank;
                            if (static_cast<long>(rq) == static_cast<long>(rb) + dir) { rb = rq; continue; }
                            runs << (first_range ? "" : ",") << ra << '-' << rb;
                            coords << (first_range ? "" : ",") << crs[qa] << '-' << cre[q - 1];
                            first_range = false; ra = rb = rq; qa = q;
                        }
                        runs << (first_range ? "" : ",") << ra << '-' << rb;
                        coords << (first_range ? "" : ",") << crs[qa] << '-' << cre[j];
                    }
                    first = false; i = j + 1;
                }
                t << runs.str() << '\t' << coords.str() << '\n';
            }
            commit_output(t, tmp, path);
        }
        if (opt.lossless) lossless_stage(out, vertices, arcs, read_states, read_names, opt.min_count, opt.threads);
        // build.json
        {
            const std::string path = out + "build.json", tmp = path + ".tmp";
            std::ofstream j(tmp.c_str());
            size_t total_bp = 0, n_side = 0;
            for (size_t i = 0; i < unitigs.size(); ++i) { total_bp += unitigs[i].sequence.size(); n_side += side[i]; }
            j << "{\n  \"schema\": \"mw-build-0.1\",\n  \"reads\": \"" << json_escape(opt.reads) << "\",\n"
              << "  \"n_reads\": " << n_total << ",\n  \"n_bases\": " << n_bases << ",\n"
              << "  \"k\": " << k << ",\n  \"s\": " << s << ",\n  \"k_user\": " << (opt.k ? "true" : "false") << ",\n"
              << "  \"k_ladder\": [";
            for (size_t i = 0; i < ladder.size(); ++i)
                j << (i ? ", " : "") << "{\"k\": " << ladder[i].k << ", \"s\": " << ladder[i].s << ", \"peak\": " << ladder[i].peak << ", \"retention\": " << ladder[i].retention << "}";
            j << "],\n  \"hpc\": " << (opt.use_hpc ? "true" : "false") << ",\n"
              << "  \"min_count\": " << opt.min_count << ",\n  \"min_count_unit\": \"distinct_reads\",\n  \"max_gap_factor\": " << opt.max_gap_factor << ",\n"
              << "  \"peak\": " << peak << ",\n  \"depth\": " << depth << ",\n"
              << "  \"n_landmark_occurrences\": " << n_landmarks << ",\n  \"n_distinct_landmarks\": " << n_distinct << ",\n"
              << "  \"n_vertices\": " << vertices.size() << ",\n  \"n_arcs\": " << arcs.size() << ",\n  \"dropped_arcs\": 0,\n"
              << "  \"n_arcs_by_grade\": {";
            bool first = true;
            for (const auto &g : grade_counts) { j << (first ? "" : ", ") << '"' << g.first << "\": " << g.second; first = false; }
            j << "},\n  \"n_unitigs\": " << unitigs.size() << ",\n  \"n_side_unitigs\": " << n_side << ",\n  \"total_bp\": " << total_bp;
            if (opt.evidence_ledger)
                j << ",\n  \"occurrence_ledger\": \"occurrences.bin\",\n"
                  << "  \"occurrence_ledger_schema\": \"SUFGOC01\",\n"
                  << "  \"full_selected_k_extractions\": 1,\n"
                  << "  \"k_sample_method\": \"bottom_hash_read_id\"";
            j << "\n}\n";
            commit_output(j, tmp, path);
        }
        std::cerr << "[mw-build] reads=" << n_total << " k=" << k << " peak=" << peak << " depth=" << depth
                  << " vertices=" << vertices.size() << " arcs=" << arcs.size() << " unitigs=" << unitigs.size() << '\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[mw-build::error] " << e.what() << '\n';
        return 2;
    }
}
