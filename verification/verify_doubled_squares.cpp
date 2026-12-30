#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Standalone C++20 exhaustive verifier for doubled square colorings (k = 5 components):
//   1. (2m+1)-doubling (Ostergard 2004, Thm 1; Hahn et al. 2002):
//      - Q_8^2 (13 colors) -> Q_17^2 (26 colors, 131,072 vertices) => lambda(Q_31), lambda(Q_32) <= 51
//      - Q_9^2 (14 colors) -> Q_19^2 (28 colors, 524,288 vertices) => lambda(Q_33), lambda(Q_34) <= 55
//   2. 2m-doubling (Hahn, Kratochvil, Siran, & Sotteau 2002, Lemmas 7.1 & 7.4):
//      - Q_9^2 (14 colors) -> Q_18^2 (28 colors, 262,144 vertices)
//   3. Theorem 2 Hamming bipartite-odd maps on Q_15 mod 48, 52, 56 (32,768 vertices).

namespace {

std::vector<uint8_t> read_q2(const std::string& path, int expected_m, int expected_K) {
    std::ifstream in(path);
    std::string hdr;
    int m = 0, K = 0;
    if (!(in >> hdr >> m >> K) || hdr != "Q2COLOR" || m != expected_m || K != expected_K) {
        throw std::runtime_error("Failed reading header of " + path);
    }
    const size_t V = size_t(1) << m;
    std::vector<uint8_t> col(V);
    for (size_t i = 0; i < V; ++i) {
        int c = -1;
        if (!(in >> c) || c < 0 || c >= K) {
            throw std::runtime_error("Invalid color entry in " + path);
        }
        col[i] = static_cast<uint8_t>(c);
    }
    return col;
}

void verify_square_coloring(const std::vector<uint8_t>& col, int n, int K, const std::string& name) {
    const size_t V = size_t(1) << n;
    if (col.size() != V) throw std::runtime_error("Size mismatch for " + name);
    uint64_t d1 = 0, d2 = 0;
    for (size_t top = 1; top < V; top <<= 1) {
        for (size_t u = 0; u < V; ++u) {
            if (u & top) continue;
            const size_t z = u | top;
            const uint8_t cu = col[u];
            ++d1;
            if (cu == col[z]) {
                throw std::runtime_error(name + " d=1 clash at " + std::to_string(u));
            }
            for (size_t low = 1; low < top; low <<= 1) {
                ++d2;
                if (cu == col[z ^ low]) {
                    throw std::runtime_error(name + " d=2 clash at " + std::to_string(u));
                }
            }
        }
    }
    const uint64_t exp_d1 = (uint64_t(V) * uint64_t(n)) / 2;
    const uint64_t exp_d2 = (uint64_t(V) * uint64_t(n) * uint64_t(n - 1)) / 4;
    if (d1 != exp_d1 || d2 != exp_d2) {
        throw std::runtime_error(name + " pair count mismatch");
    }
    std::cout << "PASS " << name << " (Q_" << n << "^2, " << K << "-coloring)"
              << " | |V|=" << V
              << " | d1_pairs=" << d1
              << " | d2_pairs=" << d2
              << " | violations=0\n";
}

void verify_hamming_bipodd(int r, int M) {
    const int b = (1 << r) - 1;
    const size_t V = size_t(1) << b;
    std::vector<int> h(V);
    for (size_t y = 0; y < V; ++y) {
        int s = 0;
        for (int bit = 0; bit < b; ++bit) {
            if ((y >> bit) & 1) s ^= (bit + 1);
        }
        int base = 3 * s;
        int val = base + ((base ^ std::popcount(y)) & 1);
        if (val < 0 || val >= M || (val & 1) != (std::popcount(y) & 1)) {
            throw std::runtime_error("BIPODD parity/range error");
        }
        h[y] = val;
    }

    uint64_t d1 = 0, d2 = 0;
    int min_cyc_gap = M;
    for (size_t top = 1; top < V; top <<= 1) {
        for (size_t u = 0; u < V; ++u) {
            if (u & top) continue;
            const size_t z = u | top;
            const int hu = h[u];
            int diff = std::abs(hu - h[z]);
            int cyc = std::min(diff, M - diff);
            if (cyc < min_cyc_gap) min_cyc_gap = cyc;
            ++d1;
            if (cyc < 2) {
                throw std::runtime_error("BIPODD d=1 cyclic gap < 2");
            }
            for (size_t low = 1; low < top; low <<= 1) {
                ++d2;
                if (hu == h[z ^ low]) {
                    throw std::runtime_error("BIPODD d=2 clash");
                }
            }
        }
    }
    std::cout << "PASS BIPODD Q_" << b << " mod " << M
              << " | |V|=" << V
              << " | min_cyclic_edge_gap=" << min_cyc_gap
              << " | d1_pairs=" << d1
              << " | d2_pairs=" << d2
              << " | violations=0\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <witnesses_dir>\n";
        return 2;
    }
    const std::string wdir = argv[1];
    try {
        // 1. (2m+1)-doubling of Q_8^2 (13 colors) -> Q_17^2 (26 colors)
        {
            auto c8 = read_q2(wdir + "/witness_Q8_sq_13col.txt", 8, 13);
            std::vector<uint8_t> c17(size_t(1) << 17);
            for (uint32_t e = 0; e < 2; ++e) {
                for (uint32_t x = 0; x < 256; ++x) {
                    uint8_t parity = static_cast<uint8_t>((std::popcount(x) + e) & 1);
                    for (uint32_t y = 0; y < 256; ++y) {
                        uint32_t idx = (e << 16) | (x << 8) | y;
                        c17[idx] = static_cast<uint8_t>(parity * 13 + c8[x ^ y]);
                    }
                }
            }
            verify_square_coloring(c17, 17, 26, "Doubled_2m+1_from_Q8");
        }

        // 2. 2m-doubling of Q_9^2 (14 colors) -> Q_18^2 (28 colors)
        auto c9 = read_q2(wdir + "/witness_Q9_sq_14col.txt", 9, 14);
        {
            std::vector<uint8_t> c18(size_t(1) << 18);
            for (uint32_t x = 0; x < 512; ++x) {
                uint8_t parity = static_cast<uint8_t>(std::popcount(x) & 1);
                for (uint32_t y = 0; y < 512; ++y) {
                    c18[(x << 9) | y] = static_cast<uint8_t>(parity * 14 + c9[x ^ y]);
                }
            }
            verify_square_coloring(c18, 18, 28, "Doubled_2m_from_Q9");
        }

        // 3. (2m+1)-doubling of Q_9^2 (14 colors) -> Q_19^2 (28 colors)
        {
            std::vector<uint8_t> c19(size_t(1) << 19);
            for (uint32_t e = 0; e < 2; ++e) {
                for (uint32_t x = 0; x < 512; ++x) {
                    uint8_t parity = static_cast<uint8_t>((std::popcount(x) + e) & 1);
                    for (uint32_t y = 0; y < 512; ++y) {
                        uint32_t idx = (e << 18) | (x << 9) | y;
                        c19[idx] = static_cast<uint8_t>(parity * 14 + c9[x ^ y]);
                    }
                }
            }
            verify_square_coloring(c19, 19, 28, "Doubled_2m+1_from_Q9");
        }

        // 4. Theorem 2 Hamming bipartite-odd maps for Q_3, Q_7, Q_15
        verify_hamming_bipodd(2, 12);
        verify_hamming_bipodd(3, 24);
        verify_hamming_bipodd(3, 26);
        verify_hamming_bipodd(3, 28);
        verify_hamming_bipodd(4, 48);
        verify_hamming_bipodd(4, 52);
        verify_hamming_bipodd(4, 56);

        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << "\n";
        return 1;
    }
}
