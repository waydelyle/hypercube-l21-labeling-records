#include <algorithm>
#include <bit>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Standalone C++20 exhaustive verifier for hypercube L(2,1)-labelings (EXPLICIT)
// and hypercube square colorings (Q2COLOR), with built-in hostile negative controls.
//
// Formats:
//   EXPLICIT <n> <claimed_span>
//   <2^n whitespace-separated non-negative decimal integers>
//
//   Q2COLOR <a> <K>
//   <2^a whitespace-separated integers in 0..K-1>

namespace {

struct Witness {
    std::string mode;
    int n = 0;
    int param = -1;
    std::vector<int> values;
};

struct VerifyStats {
    int min_val = 0;
    int max_val = 0;
    int distinct_count = 0;
    int min_edge_gap = 0;
    uint64_t d1_pairs = 0;
    uint64_t d2_pairs = 0;
};

Witness parse_stream(std::istream& in) {
    Witness w;
    std::string tok;
    if (!(in >> w.mode)) {
        throw std::runtime_error("header_missing");
    }
    if (w.mode != "EXPLICIT" && w.mode != "Q2COLOR") {
        throw std::runtime_error("header_mode");
    }
    std::string n_tok, p_tok;
    if (!(in >> n_tok >> p_tok)) {
        throw std::runtime_error("header_params");
    }
    auto parse_int = [](const std::string& s, const char* err) -> int {
        int val = 0;
        auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), val);
        if (ec != std::errc{} || ptr != s.data() + s.size()) {
            throw std::runtime_error(err);
        }
        return val;
    };
    w.n = parse_int(n_tok, "header_syntax");
    w.param = parse_int(p_tok, "header_syntax");
    if (w.n < 1 || w.n > 20 || w.param < 1) {
        throw std::runtime_error("header_range");
    }
    const size_t expected = size_t(1) << w.n;
    w.values.reserve(expected);
    while (in >> tok) {
        w.values.push_back(parse_int(tok, "syntax"));
    }
    if (!in.eof()) {
        throw std::runtime_error("io_error");
    }
    if (w.values.size() != expected) {
        throw std::runtime_error("count");
    }
    return w;
}

Witness parse_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("open_failed");
    }
    return parse_stream(in);
}

std::string serialize_witness(const Witness& w) {
    std::ostringstream out;
    out << w.mode << ' ' << w.n << ' ' << w.param << '\n';
    for (size_t i = 0; i < w.values.size(); ++i) {
        if (i) out << ' ';
        out << w.values[i];
    }
    out << '\n';
    return out.str();
}

VerifyStats verify_witness(const Witness& w, bool full_n2) {
    const size_t V = size_t(1) << w.n;
    if (w.values.size() != V) {
        throw std::runtime_error("count");
    }
    const bool is_l21 = (w.mode == "EXPLICIT");
    const int upper_limit = is_l21 ? w.param : (w.param - 1);

    int min_v = std::numeric_limits<int>::max();
    int max_v = std::numeric_limits<int>::min();
    std::vector<uint8_t> seen(static_cast<size_t>(upper_limit) + 1, 0);

    for (size_t u = 0; u < V; ++u) {
        int val = w.values[u];
        if (val < 0 || val > upper_limit) {
            throw std::runtime_error("range");
        }
        min_v = std::min(min_v, val);
        max_v = std::max(max_v, val);
        seen[static_cast<size_t>(val)] = 1;
    }

    uint64_t d1_checked = 0;
    uint64_t d2_checked = 0;
    uint64_t bad_d1 = 0;
    uint64_t bad_d2 = 0;
    int min_gap = std::numeric_limits<int>::max();
    const int req_d1_gap = is_l21 ? 2 : 1;

    if (full_n2) {
        for (size_t u = 0; u < V; ++u) {
            const int fu = w.values[u];
            for (size_t v = u + 1; v < V; ++v) {
                const int dist = std::popcount(u ^ v);
                if (dist == 1) {
                    ++d1_checked;
                    const int gap = std::abs(fu - w.values[v]);
                    if (gap < min_gap) min_gap = gap;
                    if (gap < req_d1_gap) ++bad_d1;
                } else if (dist == 2) {
                    ++d2_checked;
                    if (fu == w.values[v]) ++bad_d2;
                }
            }
        }
    } else {
        // Bijection over all unordered d=1 and d=2 pairs indexed by highest differing bit.
        for (size_t top = 1; top < V; top <<= 1) {
            for (size_t u = 0; u < V; ++u) {
                if (u & top) continue;
                const size_t z = u | top;
                const int fu = w.values[u];
                const int gap = std::abs(fu - w.values[z]);
                if (gap < min_gap) min_gap = gap;
                if (gap < req_d1_gap) ++bad_d1;
                ++d1_checked;
                for (size_t low = 1; low < top; low <<= 1) {
                    if (fu == w.values[z ^ low]) ++bad_d2;
                    ++d2_checked;
                }
            }
        }
    }

    const uint64_t expected_d1 = (uint64_t(V) * uint64_t(w.n)) / 2;
    const uint64_t expected_d2 = (uint64_t(V) * uint64_t(w.n) * uint64_t(w.n - 1)) / 4;
    if (d1_checked != expected_d1 || d2_checked != expected_d2) {
        throw std::runtime_error("pair_count");
    }
    if (bad_d1 > 0 && bad_d2 > 0) {
        throw std::runtime_error("edge_and_second");
    }
    if (bad_d1 > 0) {
        throw std::runtime_error("edge");
    }
    if (bad_d2 > 0) {
        throw std::runtime_error("second");
    }

    int distinct = 0;
    for (uint8_t s : seen) distinct += s;
    if (is_l21 && (max_v - min_v > w.param)) {
        throw std::runtime_error("span");
    }

    return VerifyStats{min_v, max_v, distinct, min_gap, d1_checked, d2_checked};
}

int run_negative_controls(const std::string& wdir) {
    int passed = 0;
    auto expect_reject = [&](const std::string& label, const std::string& payload, const std::string& expected_reason) {
        try {
            std::istringstream in(payload);
            Witness w = parse_stream(in);
            (void)verify_witness(w, false);
        } catch (const std::runtime_error& e) {
            std::string actual = e.what();
            if (actual != expected_reason) {
                std::cerr << "FAIL negative control [" << label << "]: expected reason '"
                          << expected_reason << "', got '" << actual << "'\n";
                std::exit(1);
            }
            ++passed;
            std::cout << "[REJECTED OK] #" << passed << " " << label << " (reason=" << actual << ")\n";
            return;
        }
        std::cerr << "FAIL negative control [" << label << "]: unexpectedly ACCEPTED\n";
        std::exit(1);
    };

    // Helper to find a clean d=1 mutation (creates ONLY a d=1 violation, zero d=2 violations)
    auto find_pure_d1_mutation = [](const Witness& orig) -> Witness {
        const size_t V = orig.values.size();
        for (size_t u = 0; u < V; ++u) {
            for (int bit = 0; bit < orig.n; ++bit) {
                size_t nb = u ^ (size_t(1) << bit);
                for (int delta : {-1, 1}) {
                    int candidate = orig.values[nb] + delta;
                    if (candidate < 0 || candidate > orig.param || candidate == orig.values[u]) continue;
                    // Ensure candidate does not match any distance-2 neighbor of u
                    bool d2_clash = false;
                    for (int i = 0; i < orig.n && !d2_clash; ++i) {
                        for (int j = i + 1; j < orig.n; ++j) {
                            size_t v2 = u ^ (size_t(1) << i) ^ (size_t(1) << j);
                            if (orig.values[v2] == candidate) {
                                d2_clash = true;
                                break;
                            }
                        }
                    }
                    if (!d2_clash) {
                        Witness mut = orig;
                        mut.values[u] = candidate;
                        return mut;
                    }
                }
            }
        }
        throw std::runtime_error("no_pure_d1_mutation_found");
    };

    // Helper to find a clean d=2 mutation (creates ONLY a d=2 violation, zero d=1 violations)
    auto find_pure_d2_mutation = [](const Witness& orig) -> Witness {
        const size_t V = orig.values.size();
        const int req_d1 = (orig.mode == "EXPLICIT") ? 2 : 1;
        for (size_t u = 0; u < V; ++u) {
            for (int i = 0; i < orig.n; ++i) {
                for (int j = i + 1; j < orig.n; ++j) {
                    size_t v2 = u ^ (size_t(1) << i) ^ (size_t(1) << j);
                    int candidate = orig.values[v2];
                    if (candidate == orig.values[u]) continue;
                    bool d1_clash = false;
                    for (int b = 0; b < orig.n; ++b) {
                        size_t nb = u ^ (size_t(1) << b);
                        if (std::abs(candidate - orig.values[nb]) < req_d1) {
                            d1_clash = true;
                            break;
                        }
                    }
                    if (!d1_clash) {
                        Witness mut = orig;
                        mut.values[u] = candidate;
                        return mut;
                    }
                }
            }
        }
        throw std::runtime_error("no_pure_d2_mutation_found");
    };

    // Run 7 hostile controls on Q_15 (S=25)
    {
        Witness w = parse_file(wdir + "/witness_Q15_S25.txt");
        {
            // Force a distance-1 gap-1 violation on edge (0, 1); report exact violation category
            Witness mut = w;
            int target_lbl = (w.values[1] + 1 <= w.param) ? (w.values[1] + 1) : (w.values[1] - 1);
            mut.values[0] = target_lbl;
            try {
                (void)verify_witness(mut, false);
                std::cerr << "FAIL negative control [Q15_S25 d=1 gap-1 violation]: unexpectedly ACCEPTED\n";
                std::exit(1);
            } catch (const std::runtime_error& e) {
                std::string reason = e.what();
                if (reason != "edge" && reason != "edge_and_second") {
                    std::cerr << "FAIL negative control [Q15_S25 d=1 gap-1 violation]: unexpected reason '"
                              << reason << "'\n";
                    std::exit(1);
                }
                ++passed;
                std::cout << "[REJECTED OK] #" << passed
                          << " Q15_S25 d=1 gap-1 violation on edge (0,1) (reason=" << reason << ")\n";
            }
        }
        expect_reject("Q15_S25 pure d=2 tie violation", serialize_witness(find_pure_d2_mutation(w)), "second");
        {
            Witness mut = w;
            mut.values[0] = 26;
            expect_reject("Q15_S25 out-of-range label (26 > 25)", serialize_witness(mut), "range");
        }
        {
            Witness mut = w;
            mut.values[0] = -1;
            expect_reject("Q15_S25 negative label (-1)", serialize_witness(mut), "range");
        }
        {
            Witness mut = w;
            mut.values.pop_back();
            expect_reject("Q15_S25 truncated file (missing final token)", serialize_witness(mut), "count");
        }
        {
            Witness mut = w;
            mut.values.push_back(mut.values.back());
            expect_reject("Q15_S25 extra token (duplicate final token)", serialize_witness(mut), "count");
        }
        {
            std::string raw = serialize_witness(w);
            size_t pos = raw.find(' ', raw.find('\n'));
            raw.insert(pos, ".0");
            expect_reject("Q15_S25 malformed non-integer token (.0)", raw, "syntax");
        }
    }

    // Run 6 hostile controls on Q_16 (S=27)
    {
        Witness w = parse_file(wdir + "/witness_Q16_S27.txt");
        expect_reject("Q16_S27 pure d=1 gap-1 violation", serialize_witness(find_pure_d1_mutation(w)), "edge");
        expect_reject("Q16_S27 pure d=2 tie violation", serialize_witness(find_pure_d2_mutation(w)), "second");
        {
            Witness mut = w;
            mut.values[0] = 28;
            expect_reject("Q16_S27 out-of-range label (28 > 27)", serialize_witness(mut), "range");
        }
        {
            Witness mut = w;
            mut.values.pop_back();
            expect_reject("Q16_S27 truncated file (missing final token)", serialize_witness(mut), "count");
        }
        {
            Witness mut = w;
            mut.values.push_back(mut.values.back());
            expect_reject("Q16_S27 extra token (duplicate final token)", serialize_witness(mut), "count");
        }
        {
            std::string raw = serialize_witness(w);
            size_t pos = raw.find(' ', raw.find('\n'));
            raw.insert(pos, ".0");
            expect_reject("Q16_S27 malformed non-integer token (.0)", raw, "syntax");
        }
    }

    // Run 1 pure d=1 control on Q_15 (S=27, superseded witness) + 2 square-coloring controls
    {
        Witness w15_27 = parse_file(wdir + "/witness_Q15_S27.txt");
        expect_reject("Q15_S27 pure d=1 gap-1 violation", serialize_witness(find_pure_d1_mutation(w15_27)), "edge");
        Witness w8 = parse_file(wdir + "/witness_Q8_sq_13col.txt");
        expect_reject("Q8_sq_13col pure d=2 tie violation", serialize_witness(find_pure_d2_mutation(w8)), "second");
        Witness w9 = parse_file(wdir + "/witness_Q9_sq_14col.txt");
        expect_reject("Q9_sq_14col pure d=2 tie violation", serialize_witness(find_pure_d2_mutation(w9)), "second");
    }

    std::cout << "NEGATIVE_CONTROLS_PASS: " << passed << "/" << passed << " hostile mutations strictly rejected.\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  " << argv[0] << " <witness_file> [--full-n2]\n"
                  << "  " << argv[0] << " --negative-controls <witnesses_dir>\n";
        return 2;
    }

    try {
        if (std::string(argv[1]) == "--negative-controls") {
            if (argc < 3) {
                std::cerr << "ERROR: --negative-controls requires <witnesses_dir>\n";
                return 2;
            }
            return run_negative_controls(argv[2]);
        }

        const std::string path = argv[1];
        bool full_n2 = false;
        for (int i = 2; i < argc; ++i) {
            if (std::string(argv[i]) == "--full-n2") full_n2 = true;
        }

        Witness w = parse_file(path);
        VerifyStats st = verify_witness(w, full_n2);
        const size_t V = size_t(1) << w.n;

        if (w.mode == "EXPLICIT") {
            std::cout << "PASS L(2,1) Q_" << w.n
                      << " | |V|=" << V
                      << " | labels=[" << st.min_val << ", " << st.max_val << "]"
                      << " | span=" << (st.max_val - st.min_val)
                      << " | distinct=" << st.distinct_count
                      << " | min_edge_gap=" << st.min_edge_gap
                      << " | d1_pairs=" << st.d1_pairs
                      << " | d2_pairs=" << st.d2_pairs
                      << " | violations=0"
                      << (full_n2 ? " [EXHAUSTIVE O(V^2)]" : " [EXACT ALL-PAIRS]")
                      << "\n";
        } else {
            std::cout << "PASS Q_" << w.n << "^2 " << w.param << "-coloring"
                      << " | |V|=" << V
                      << " | colors=[" << st.min_val << ", " << st.max_val << "]"
                      << " | distinct=" << st.distinct_count
                      << " | d1_pairs=" << st.d1_pairs
                      << " | d2_pairs=" << st.d2_pairs
                      << " | violations=0\n";
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "REJECT: " << e.what() << "\n";
        return 1;
    }
}
