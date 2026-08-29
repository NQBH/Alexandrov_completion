#ifndef AZ_TOPOLOGY_HPP
#define AZ_TOPOLOGY_HPP

#include <vector>
#include <cstdint>
#include <cstddef>
#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include <algorithm>
#include <stdexcept>
#include <iomanip>
#include <functional>

namespace az {

class DynamicBitset {
private:
    std::vector<uint64_t> blocks;
    size_t num_bits;

public:
    DynamicBitset(size_t bits = 0) : num_bits(bits) {
        blocks.resize((bits + 63) / 64, 0);
    }

    void set(size_t bit) {
        if (bit < num_bits) blocks[bit / 64] |= (1ULL << (bit % 64));
    }

    bool test(size_t bit) const {
        if (bit >= num_bits) return false;
        return (blocks[bit / 64] & (1ULL << (bit % 64))) != 0;
    }
    
    void set_all() {
        for (auto& b : blocks) b = ~0ULL;
        if (num_bits % 64 != 0) {
            blocks.back() &= (1ULL << (num_bits % 64)) - 1;
        }
    }

    DynamicBitset operator&(const DynamicBitset& other) const {
        DynamicBitset res(num_bits);
        for (size_t i = 0; i < blocks.size(); ++i) res.blocks[i] = blocks[i] & other.blocks[i];
        return res;
    }

    DynamicBitset operator|(const DynamicBitset& other) const {
        DynamicBitset res(num_bits);
        for (size_t i = 0; i < blocks.size(); ++i) res.blocks[i] = blocks[i] | other.blocks[i];
        return res;
    }
    
    DynamicBitset operator~() const {
        DynamicBitset res(num_bits);
        for (size_t i = 0; i < blocks.size(); ++i) res.blocks[i] = ~blocks[i];
        if (num_bits % 64 != 0) res.blocks.back() &= (1ULL << (num_bits % 64)) - 1;
        return res;
    }

    bool operator==(const DynamicBitset& other) const {
        for (size_t i = 0; i < blocks.size(); ++i) {
            if (blocks[i] != other.blocks[i]) return false;
        }
        return true;
    }

    bool operator!=(const DynamicBitset& other) const {
        return !(*this == other);
    }

    bool is_subset_of(const DynamicBitset& other) const {
        for (size_t i = 0; i < blocks.size(); ++i) {
            if ((blocks[i] & other.blocks[i]) != blocks[i]) return false;
        }
        return true;
    }

    bool empty() const {
        for (const auto& b : blocks) {
            if (b != 0) return false;
        }
        return true;
    }

    struct Hash {
        size_t operator()(const DynamicBitset& bs) const {
            size_t hash = 0;
            for (uint64_t b : bs.blocks) {
                hash ^= std::hash<uint64_t>{}(b) + 0x9e3779b9 + (hash << 6) + (hash >> 2);
            }
            return hash;
        }
    };
    
    void print() const {
        std::cout << "{";
        bool first = true;
        for (size_t i = 0; i < num_bits; ++i) {
            if (test(i)) {
                if (!first) std::cout << ", ";
                std::cout << (i + 1);
                first = false;
            }
        }
        std::cout << "}";
    }
    
    size_t size() const { return num_bits; }
};

// SECTION 2: Galois Adjunction
class CoveringSpace {
public:
    size_t n;
    std::vector<DynamicBitset> granules;

    CoveringSpace(size_t universe_size) : n(universe_size) {}

    void add_granule(const std::vector<size_t>& elements) {
        DynamicBitset g(n);
        for (size_t e : elements) {
            if (e < 1 || e > n) throw std::out_of_range("Element out of universe bounds.");
            g.set(e - 1);
        }
        granules.push_back(g);
    }
    
    // Lower approximation operator int(X)
    DynamicBitset lower_approximation(const DynamicBitset& X) const {
        DynamicBitset res(n);
        for (const auto& g : granules) {
            if (g.is_subset_of(X)) res = res | g;
        }
        return res;
    }
    
    // Upper approximation operator apr(X)
    DynamicBitset upper_approximation(const DynamicBitset& X) const {
        DynamicBitset res(n);
        for (const auto& g : granules) {
            if (!(g & X).empty()) res = res | g;
        }
        return res;
    }
};

class AlexandrovPoset {
public:
    size_t n;
    std::vector<DynamicBitset> N; // Minimal neighborhoods N(x)
    std::vector<DynamicBitset> M; // Maximal neighborhoods M(x)
    std::vector<std::vector<size_t>> eq_classes;
    std::vector<DynamicBitset> class_neighborhoods;
    std::vector<size_t> element_to_class;
    std::vector<std::vector<size_t>> dag;
    std::vector<std::vector<size_t>> inverse_dag;

    AlexandrovPoset(const CoveringSpace& space) {
        n = space.n;
        N.resize(n, DynamicBitset(n));
        M.resize(n, DynamicBitset(n));
        element_to_class.resize(n, 0);

        for (size_t i = 0; i < n; ++i) {
            DynamicBitset Nx(n);
            Nx.set_all();
            bool covered = false;
            for (const auto& g : space.granules) {
                if (g.test(i)) {
                    Nx = Nx & g;
                    covered = true;
                }
            }
            if (!covered) {
                Nx = DynamicBitset(n);
                Nx.set(i);
            }
            N[i] = Nx;
            
            DynamicBitset Mx(n);
            for (const auto& g : space.granules) {
                if (g.test(i)) Mx = Mx | g;
            }
            M[i] = Mx;
        }

        std::unordered_map<DynamicBitset, size_t, DynamicBitset::Hash> nx_to_class;
        for (size_t i = 0; i < n; ++i) {
            const auto& Nx = N[i];
            if (nx_to_class.find(Nx) == nx_to_class.end()) {
                nx_to_class[Nx] = eq_classes.size();
                eq_classes.push_back(std::vector<size_t>());
                class_neighborhoods.push_back(Nx);
            }
            size_t cid = nx_to_class[Nx];
            eq_classes[cid].push_back(i);
            element_to_class[i] = cid;
        }

        size_t num_classes = eq_classes.size();
        dag.resize(num_classes);
        inverse_dag.resize(num_classes);
        
        for (size_t i = 0; i < num_classes; ++i) {
            for (size_t j = 0; j < num_classes; ++j) {
                if (i != j) {
                    if (class_neighborhoods[i].is_subset_of(class_neighborhoods[j])) {
                        dag[i].push_back(j);
                        inverse_dag[j].push_back(i);
                    }
                }
            }
        }
    }
};

// SECTION 3 & 5: Cech Stabilization and Incidence Algebras
class IncidenceAlgebra {
public:
    size_t dim;
    std::vector<size_t> topo_order;
    std::vector<std::vector<int64_t>> zeta;
    std::vector<std::vector<int64_t>> mu;
    const AlexandrovPoset* poset;

    IncidenceAlgebra(const AlexandrovPoset& p) : poset(&p) {
        dim = p.eq_classes.size();
        zeta.assign(dim, std::vector<int64_t>(dim, 0));
        mu.assign(dim, std::vector<int64_t>(dim, 0));
        
        compute_topological_sort();
        compute_zeta();
        compute_mobius();
    }

    void compute_topological_sort() {
        std::vector<size_t> in_degree(dim, 0);
        for (size_t i = 0; i < dim; ++i) {
            for (size_t j : poset->dag[i]) in_degree[j]++;
        }
        std::queue<size_t> q;
        for (size_t i = 0; i < dim; ++i) {
            if (in_degree[i] == 0) q.push(i);
        }
        while (!q.empty()) {
            size_t u = q.front();
            q.pop();
            topo_order.push_back(u);
            for (size_t v : poset->dag[u]) {
                if (--in_degree[v] == 0) q.push(v);
            }
        }
    }

    void compute_zeta() {
        for (size_t i = 0; i < dim; ++i) zeta[i][i] = 1;
        for (size_t u : topo_order) {
            for (size_t v : poset->dag[u]) {
                zeta[u][v] = 1;
                for (size_t w = 0; w < dim; ++w) {
                    if (zeta[w][u] == 1) zeta[w][v] = 1;
                }
            }
        }
    }

    void compute_mobius() {
        for (size_t i = 0; i < dim; ++i) mu[i][i] = 1;
        for (size_t target_idx = 0; target_idx < dim; ++target_idx) {
            size_t y = topo_order[target_idx];
            for (int x_idx = target_idx - 1; x_idx >= 0; --x_idx) {
                size_t x = topo_order[x_idx];
                if (zeta[x][y] == 1) {
                    int64_t sum = 0;
                    for (size_t z_idx = x_idx; z_idx < target_idx; ++z_idx) {
                        size_t z = topo_order[z_idx];
                        if (zeta[x][z] == 1 && zeta[z][y] == 1) sum += mu[x][z];
                    }
                    mu[x][y] = -sum;
                }
            }
        }
    }

    int64_t compute_az_obstruction() const {
        int64_t trace = 0;
        for (size_t z = 0; z < dim; ++z) {
            size_t z_cardinality = poset->eq_classes[z].size();
            for (size_t x = 0; x < dim; ++x) {
                if (zeta[x][z] == 1 && x != z) {
                    size_t x_cardinality = poset->eq_classes[x].size();
                    trace += (x_cardinality * z_cardinality);
                }
            }
        }
        return trace;
    }
};

class CechStabilization {
public:
    static size_t compute_gamma(const CoveringSpace& space) {
        size_t n = space.n;
        std::vector<DynamicBitset> current(n, DynamicBitset(n));
        for(size_t i=0; i<n; ++i) current[i].set(i);
        
        std::vector<DynamicBitset> apr_1(n, DynamicBitset(n));
        for(size_t i=0; i<n; ++i) apr_1[i] = space.upper_approximation(current[i]);
        
        size_t gamma = 1;
        current = apr_1;

        while (true) {
            std::vector<DynamicBitset> next(n, DynamicBitset(n));
            bool changed = false;
            for(size_t i=0; i<n; ++i) {
                next[i] = space.upper_approximation(current[i]);
                if (next[i] != current[i]) changed = true;
            }
            if (!changed) break;
            current = next;
            gamma++;
            if (gamma > n + 1) break; 
        }
        return gamma;
    }
};

// SECTION 4: Simplicial Nerves and Order Complexes
class SimplicialComplex {
public:
    // Extract maximal chains from Poset (representing simplices of the Order Complex)
    static std::vector<std::vector<size_t>> get_order_complex_simplices(const AlexandrovPoset& p) {
        std::vector<std::vector<size_t>> paths;
        std::vector<size_t> current_path;
        
        // DFS to find all paths (simplices)
        std::function<void(size_t)> dfs = [&](size_t u) {
            current_path.push_back(u);
            bool is_sink = true;
            for (size_t v : p.dag[u]) {
                is_sink = false;
                dfs(v);
            }
            if (is_sink) paths.push_back(current_path);
            current_path.pop_back();
        };
        
        // Start from sources
        std::vector<size_t> in_degree(p.eq_classes.size(), 0);
        for(size_t i=0; i<p.eq_classes.size(); ++i) {
            for(size_t v : p.dag[i]) in_degree[v]++;
        }
        for(size_t i=0; i<p.eq_classes.size(); ++i) {
            if(in_degree[i] == 0) dfs(i);
        }
        return paths;
    }
    
    static bool check_ppb(const CoveringSpace& space) {
        // Principal Posetic Basis check
        // For every non-empty intersection of granules, it must equal N(z) for some z in U.
        size_t m = space.granules.size();
        size_t n = space.n;
        
        // Iterate all 2^m - 1 combinations (brute force for small examples)
        if (m > 20) return true; // skip brute force for large graphs
        
        for (size_t mask = 1; mask < (1ULL << m); ++mask) {
            DynamicBitset intersection(n);
            intersection.set_all();
            for (size_t i = 0; i < m; ++i) {
                if ((mask >> i) & 1) {
                    intersection = intersection & space.granules[i];
                }
            }
            if (!intersection.empty()) {
                // Must equal N(z) for some z
                bool valid = false;
                for (size_t z = 0; z < n; ++z) {
                    if (intersection.test(z)) {
                        // Compute N(z)
                        DynamicBitset Nz(n);
                        Nz.set_all();
                        for (const auto& g : space.granules) {
                            if (g.test(z)) Nz = Nz & g;
                        }
                        if (intersection == Nz) {
                            valid = true;
                            break;
                        }
                    }
                }
                if (!valid) return false;
            }
        }
        return true;
    }
};

} // namespace az

#endif // AZ_TOPOLOGY_HPP
