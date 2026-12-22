// Sapling-CN scoring core: the loss of many clone trees at once, on a pool of threads.
//
// A tree is given by its parent array, the SNV clusters on the edge into every clone, the
// copy-number events on the edge into every clone ((segment, x, y): segment s acquires
// state (x, y)), and per clone whether the edge into it is a whole-genome doubling (every
// segment from (a, b) to (2a, 2b)). Scoring a tree is the same as sapling.cn.grow.score:
//   1. the state of every clone on every segment (the nearest event at or above it, doubled
//      across a doubling edge);
//   2. for every cluster c on the edge into w and every segment s with SNVs of c, the
//      multiplicities (over the clones) that an SNV of c on s may have (snv_options);
//   3. alternately, every SNV takes its options' best fit to its reads in all samples given
//      the usages, and fastppm-CN fits the usages of every sample given the multiplicities
//      (started from the last usages), at most `rounds` times or until no multiplicity changes.
//      The fit of an SNV to its reads is fastppm-CN's SNV row loss (error_rate nu): the binomial NLL of the VAF
//      y / hat c_s, clipped to [1e-12, 1 - 1e-12] (nu = 0), or the read-error loss (nu > 0): a read shows the variant
//      with probability t = nu + (1 - 2 nu) y / hat c_s, and -log is continued below tau = nu by its tangent, so the
//      loss is finite at every y (CopyNumberADMM::snv_row_loss; the solves get Instance::error_rate = {nu}).
//      vaf_cap (default true, nu > 0 only): the variant-read term is held at its value at t = 1 - nu above it
//      (-log min(t, 1 - nu), i.e. the VAF clipped at 1 in the variant term; B_v(min(t, 1 - nu)) for the beta-binomial
//      loss), in the choice and in the solves (Instance::vaf_cap); a row without reference reads then gains nothing
//      from a VAF above 1. With nu = 0 the loss is the binomial one on [0, 1] and the cap does nothing.
//      With a finite precision zeta_p (set_precision) the row loss in sample p is the beta-binomial loss of fastppm-CN
//      (Instance::precision {zeta_p}; each lnGamma bracket continued below tau = nu by its tangent), evaluated per SNV
//      (not linear in the reads), and merge_rows is off.
//      The reads may be real-valued (0 <= v <= d, finite): the effective counts (k v, k d) of grow.py's precision_mode
//      "effective" (k = 1 / (1 + (d - 1) / (zeta_p + 1)), the beta-binomial's variance in a loss linear in the reads)
//      use the binomial / read-error row loss above, and merged rows (sums of k v, k d) stay exact.
//      With the prior "copy", the best fit is the MAP: the row loss minus the log prior on
//      mutated copy numbers, sum_j omega_j P(vector | SNV birth position j), and after every
//      choice the SNV birth weights omega of every (cluster, segment) whose edge changes the
//      segment (a copy-number event, or a doubling of a state other than (0, 0)) take a step that
//      lowers the objective (omega_step). Across a doubling every mutated count doubles exactly. The prior is conditioned on
//      the SNV being present: divided by sum_j omega_j (1 - P(lost | j)).
// The loss of a tree is the sum over the samples of the fastppm-CN loss and of the squared
// error of the calls of states that no clone has, plus (prior "copy") -sum_i log prior(M_i)
// - alpha sum log omega.
//
// Options of the solves (none changes the problem; see the Scorer constructor and score_ex):
//   merge_rows: the SNVs of one segment with the same chosen multiplicities are one row of fastppm-CN
//     with their reads summed (regrouped after every choice). The binomial loss without its constant
//     binomial coefficients, which fastppm-CN uses, is then the same function of the frequencies; so is the
//     read-error loss (linear in the reads v and d - v at one probability t).
//   warm_state: every solve after the first of a tree starts from the full ADMM state of the tree's
//     previous solve (frequencies, multipliers, y-update starts; rows matched by (segment or SNV,
//     multiplicities)), and score_ex can keep the final states of the best screened trees and start
//     their full scores from them.
//   kappa (score_ex): the penalty factor of every sample given, instead of its prediction.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <set>
#include <memory>
#include <thread>
#include <unordered_map>
#include <tuple>
#include <vector>

#include "Solvers/CopyNumberADMM/Solver.h"

namespace py = pybind11;
using State = std::pair<int, int>;
using Call = std::tuple<int, int, double>;  // (x, y, fraction)

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

int allele(const State& st, int h) { return h == 0 ? st.first : st.second; }

// -log t continued below tau by its tangent at tau (fastppm-CN's read-error loss, CopyNumberADMM::snv_row_loss)
inline double nlog_ext(double t, double tau) { return t >= tau ? -std::log(t) : -std::log(tau) - (t - tau) / tau; }

struct Tree {
    std::vector<int> parent;
    std::vector<std::vector<int>> clusters;                   // clusters on the edge into v
    std::vector<std::vector<std::tuple<int, int, int>>> cn;   // (s, x, y) on the edge into v
    std::vector<int> dbl;                                     // 1: the edge into v is a doubling
};

// Mutated copies in a child with xc copies of the allele, given c mutated of xp in its parent
// (across a doubling, dbl: exactly 2c).
std::vector<int> counts(int xp, int xc, int c, bool dbl) {
    if (dbl) return {2 * c};
    if (c == 0 || xp == xc) return {c};
    if (c == xp) return {xc};
    std::vector<int> out;
    if (xc > xp) {
        for (int x = c; x <= c + xc - xp; ++x) out.push_back(x);
    } else {
        for (int x = std::max(0, xc - (xp - c)); x <= std::min(c, xc); ++x) out.push_back(x);
    }
    return out;
}

using Assign = std::vector<std::pair<int, int>>;  // (clone, mutated copies)
using Big = unsigned __int128;

Big comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    Big out = 1;
    for (int j = 1; j <= k; ++j) out = out * static_cast<Big>(n - k + j) / static_cast<Big>(j);  // exact at every step
    return out;
}

Big rising(int x, int m) {
    Big out = 1;
    for (int j = 0; j < m; ++j) out *= static_cast<Big>(x + j);
    return out;
}

// The limits of transition(): a copy-number event may set an allele to at most MAX_COPIES copies, from at most MAX_START
// (above 30 only below a doubling, or below an event that no SNV passes); then every product below fits 128 bits. A tree
// with an event beyond them has no option for the SNVs that pass it (Options::beyond_limit), so its loss is infinite.
constexpr int MAX_COPIES = 30, MAX_START = 200;

// Port of sapling.cn.tree.transition: P(k2 | k) for an allele going from n to n2 copies with k
// mutated (hypergeometric for a loss, Polya urn for a gain, 0 terminal), as double(num) / double(den).
// Across a doubling (dbl): k2 = 2k with probability 1.
double transition(int n, int n2, int k, int k2, bool dbl) {
    if (dbl) return k2 == 2 * k ? 1.0 : 0.0;
    if (k == 0 || n2 == n) return k2 == k ? 1.0 : 0.0;
    if (n2 > MAX_COPIES || n > MAX_START) throw std::logic_error("transition beyond its limits");  // see beyond_limit
    Big num, den;
    if (n2 < n) {
        num = comb(k, k2) * comb(n - k, n2 - k2);
        den = comb(n, n2);
    } else {
        if (k == n) return k2 == n2 ? 1.0 : 0.0;
        const int d = n2 - n, j = k2 - k;
        if (j < 0 || j > d) return 0.0;
        num = comb(d, j) * rising(k, j) * rising(n - k, d - j);
        den = rising(n, d);
    }
    return static_cast<double>(num) / static_cast<double>(den);
}

double hit(const State& st, int h) { return static_cast<double>(allele(st, h)) / static_cast<double>(st.first + st.second); }

// An option of an SNV: from the SNV birth positions (before, after) of its edge, and its prior given each.
// SNV birth weights given to segment_losses / cluster_losses: {(c, s): [omega_before]} (two positions) or
// {(c, s): [before, mid, after]} (three positions)
using Omega = std::map<std::pair<int, int>, std::vector<double>>;

// {(c, s): omega_before (a float) or (before, mid, after)} from Python
inline Omega omega_arg(const py::object& omega) {
    Omega om;
    for (auto item : omega.cast<py::dict>()) {
        const auto key = item.first.cast<std::pair<int, int>>();
        if (py::isinstance<py::float_>(item.second) || py::isinstance<py::int_>(item.second))
            om[key] = {item.second.cast<double>()};
        else
            om[key] = item.second.cast<std::vector<double>>();
    }
    return om;
}

struct Entry {
    bool before = false, after = false;
    double pb = 0.0, pa = 0.0;
    bool mid = false;   // three SNV birth positions (a doubling edge with an event on the segment): between them
    double pm = 0.0;
};

// Whether the edge into w is a doubling that also carries a copy-number event on the segment (doubling_events on):
// the state of w differs from the doubled parent state (port of sapling.cn.tree.is_dev).
inline bool is_dev(const std::vector<State>& st, const std::vector<int>& parent, const std::vector<int>& dbl, int w) {
    if (!dbl[w]) return false;
    const State& a = st[parent[w]];
    return st[w] != State{2 * a.first, 2 * a.second};
}

// Port of sapling.cn.tree.snv_option_table (same options, same order, same cap, same priors).
struct Options {
    const std::vector<State>& st;                 // state of every clone on the segment
    const std::vector<std::vector<int>>& ch;
    const std::vector<int>& dbl;                  // 1: the edge into the clone is a doubling
    int cap;

    // whether the edge x -> y is a doubling with an event on the segment (doubling, then the event)
    bool dev(int x, int y) const { return dbl[y] && st[y] != State{2 * st[x].first, 2 * st[x].second}; }
    std::vector<int> edge_counts(int x, int y, int h, int c) const {
        if (dev(x, y)) return counts(2 * allele(st[x], h), allele(st[y], h), 2 * c, false);
        return counts(allele(st[x], h), allele(st[y], h), c, dbl[y] != 0);
    }
    double edge_transition(int x, int y, int h, int k, int k2) const {
        if (dev(x, y)) return transition(2 * allele(st[x], h), allele(st[y], h), 2 * k, k2, false);
        return transition(allele(st[x], h), allele(st[y], h), k, k2, dbl[y] != 0);
    }

    // Whether an event on the edge into w or on an edge below it changes an allele beyond the limits of transition()
    // (port of sapling.cn.tree.beyond_limit). A doubling alone is no such change: every count doubles exactly.
    bool beyond_limit(const std::vector<int>& parent, int w) const {
        const int t = dbl[w] ? 2 : 1;
        for (int h = 0; h < 2; ++h) {
            const int a = t * allele(st[parent[w]], h), b = allele(st[w], h);
            if (a != b && (b > MAX_COPIES || a > MAX_START)) return true;
        }
        for (int y : ch[w])
            if (beyond_limit(parent, y)) return true;
        return false;
    }

    // assignments for the strict subtree of x, given c mutated copies of allele h at x
    std::vector<Assign> below(int h, int x, int c) const {
        std::vector<std::vector<Assign>> per_child;
        for (int y : ch[x]) {
            std::vector<Assign> opts;
            for (int cy : edge_counts(x, y, h, c)) {
                for (const Assign& rest : below(h, y, cy)) {
                    Assign a{{y, cy}};
                    a.insert(a.end(), rest.begin(), rest.end());
                    opts.push_back(std::move(a));
                    if (static_cast<int>(opts.size()) >= cap) break;
                }
            }
            per_child.push_back(std::move(opts));
        }
        std::vector<Assign> res;
        for (const auto& o : per_child)
            if (o.empty()) return {Assign{}};
        std::vector<size_t> idx(per_child.size(), 0);
        while (true) {  // cartesian product, the last factor fastest (itertools.product)
            Assign a;
            for (size_t j = 0; j < per_child.size(); ++j) a.insert(a.end(), per_child[j][idx[j]].begin(), per_child[j][idx[j]].end());
            res.push_back(std::move(a));
            if (static_cast<int>(res.size()) >= cap) break;
            int j = static_cast<int>(per_child.size()) - 1;
            while (j >= 0 && ++idx[j] == per_child[j].size()) idx[j--] = 0;
            if (j < 0) break;
        }
        return res;
    }

    // multiplicity vectors (over the clones) of an SNV introduced on the edge into w, sorted, with their priors; none
    // beyond the limits of transition()
    std::map<std::vector<int>, Entry> of(const std::vector<int>& parent, int w, bool event_at_w) const {
        const int k = parent.size(), p = parent[w];
        std::map<std::vector<int>, Entry> vecs;
        if (beyond_limit(parent, w)) return vecs;
        if (is_dev(st, parent, dbl, w)) return of_dev(parent, w);
        for (int h = 0; h < 2; ++h) {
            std::vector<int> starts, bef;
            if (allele(st[w], h) >= 1) starts.push_back(1);                       // after the change
            if (event_at_w && allele(st[p], h) >= 1)                               // before it
                for (int c : counts(allele(st[p], h), allele(st[w], h), 1, dbl[w] != 0))
                    if (c >= 1) bef.push_back(c);
            std::sort(bef.begin(), bef.end());
            starts.insert(starts.end(), bef.begin(), bef.end());
            std::sort(starts.begin(), starts.end());
            starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
            for (int cw : starts) {
                const bool is_after = cw == 1 && allele(st[w], h) >= 1;
                const bool is_before = event_at_w && allele(st[p], h) >= 1 && std::binary_search(bef.begin(), bef.end(), cw);
                for (const Assign& rest : below(h, w, cw)) {
                    std::vector<int> vec(k, 0);
                    vec[w] = cw;
                    double pt = 1.0;
                    for (auto [y, cy] : rest) {
                        vec[y] = cy;
                        pt *= edge_transition(parent[y], y, h, vec[parent[y]], cy);
                    }
                    Entry& e = vecs[vec];
                    if (is_before) {
                        e.before = true;
                        e.pb += hit(st[p], h) * transition(allele(st[p], h), allele(st[w], h), 1, cw, dbl[w] != 0) * pt;
                    }
                    if (is_after) {
                        e.after = true;
                        e.pa += hit(st[w], h) * pt;
                    }
                }
            }
        }
        return {vecs.begin(), vecs.end()};
    }

    // Port of sapling.cn.tree._dev_table: three SNV birth positions on a doubling edge with an event on the segment,
    // before the doubling (pb), between the doubling and the event (pm), after the event (pa).
    std::map<std::vector<int>, Entry> of_dev(const std::vector<int>& parent, int w) const {
        const int k = parent.size(), p = parent[w];
        const State D{2 * st[p].first, 2 * st[p].second};
        std::map<std::vector<int>, Entry> vecs;
        for (int h = 0; h < 2; ++h) {
            const int xw = allele(st[w], h), xd = allele(D, h);
            std::vector<int> aft, bef, mid;
            if (xw >= 1) aft.push_back(1);
            if (allele(st[p], h) >= 1)
                for (int c : counts(xd, xw, 2, false))
                    if (c >= 1) bef.push_back(c);
            if (xd >= 1)
                for (int c : counts(xd, xw, 1, false))
                    if (c >= 1) mid.push_back(c);
            std::vector<int> starts(aft);
            starts.insert(starts.end(), bef.begin(), bef.end());
            starts.insert(starts.end(), mid.begin(), mid.end());
            std::sort(starts.begin(), starts.end());
            starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
            for (int cw : starts) {
                const bool ia = std::find(aft.begin(), aft.end(), cw) != aft.end();
                const bool ib = std::find(bef.begin(), bef.end(), cw) != bef.end();
                const bool im = std::find(mid.begin(), mid.end(), cw) != mid.end();
                for (const Assign& rest : below(h, w, cw)) {
                    std::vector<int> vec(k, 0);
                    vec[w] = cw;
                    double pt = 1.0;
                    for (auto [y, cy] : rest) {
                        vec[y] = cy;
                        pt *= edge_transition(parent[y], y, h, vec[parent[y]], cy);
                    }
                    Entry& e = vecs[vec];
                    if (ib) {
                        e.before = true;
                        e.pb += hit(st[p], h) * transition(xd, xw, 2, cw, false) * pt;
                    }
                    if (im) {
                        e.mid = true;
                        e.pm += hit(D, h) * transition(xd, xw, 1, cw, false) * pt;
                    }
                    if (ia) {
                        e.after = true;
                        e.pa += hit(st[w], h) * pt;
                    }
                }
            }
        }
        return vecs;
    }
};

// (P(lost | before), P(lost | mid)) on a doubling edge with an event on the segment (port of tree.p_lost_dev)
inline std::pair<double, double> p_lost_dev(const std::vector<State>& st, const std::vector<int>& parent, int w) {
    const int p = parent[w];
    const State D{2 * st[p].first, 2 * st[p].second};
    double lb = 0.0, lm = 0.0;
    for (int h = 0; h < 2; ++h)
        if (allele(st[p], h) >= 1) {
            lb += hit(st[p], h) * transition(allele(D, h), allele(st[w], h), 2, 0, false);
            lm += hit(D, h) * transition(allele(D, h), allele(st[w], h), 1, 0, false);
        }
    return {lb, lm};
}

// The options of a group as score_one and group_loss use them: multiplicity vectors (sorted) and their entries.
struct OptTable {
    std::vector<std::vector<int>> O;
    std::vector<Entry> E;
};

struct VecHash {
    size_t operator()(const std::vector<int>& v) const {
        uint64_t h = 1469598103934665603ULL;
        for (int x : v) {
            h ^= static_cast<uint64_t>(static_cast<uint32_t>(x)) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            h *= 1099511628211ULL;
        }
        return static_cast<size_t>(h);
    }
};

struct Result {
    double loss = INF, lower = INF;
    std::vector<std::vector<double>> u;  // P x k
    std::vector<std::vector<int>> M;     // n x k, the multiplicities the usages were fitted to
    std::vector<double> kappa;           // P, of the last solve (empty: no solve)
    long iterations = 0, solves = 0;     // ADMM iterations and solves of fastppm-CN
};

// ADMM state of one solve of a tree (one sample), with the key of every SNV row to match rows across solves.
struct SampleState {
    int width = 0;                       // key length: 1 + k
    std::vector<int> keys;               // rows x width: (segment, or SNV for unmerged rows; multiplicities)
    CopyNumberADMM::WarmState w;         // multipliers: SNV rows, then the state rows
    int snv_rows = 0;
};
struct TreeState {
    std::vector<SampleState> s;          // per sample
};

class Scorer {
public:
    Scorer(py::array_t<int, py::array::c_style | py::array::forcecast> seg,
           py::array_t<double, py::array::c_style | py::array::forcecast> variant,
           py::array_t<double, py::array::c_style | py::array::forcecast> total,
           py::array_t<int, py::array::c_style | py::array::forcecast> cluster,
           std::vector<std::vector<std::vector<Call>>> calls,
           std::vector<std::vector<double>> chat,
           std::vector<std::vector<double>> weight,
           double kappa, double eps, int threads, int cap, const std::string& prior, double alpha,
           bool merge_rows, bool warm_state, bool merge_clip, double error_rate, const std::string& cn_loss,
           py::object copy_numbers, bool vaf_cap)
        : calls_(std::move(calls)), chat_(std::move(chat)), weight_(std::move(weight)),
          kappa_(kappa), eps_(eps), threads_(std::max(1, threads)), cap_(cap), prior_(prior == "copy"), alpha_(alpha),
          merge_rows_(merge_rows), warm_state_(warm_state), merge_clip_(merge_clip), nu_(error_rate), vcap_(vaf_cap) {
        if (prior != "copy" && prior != "none") throw std::invalid_argument("prior must be 'copy' or 'none'");
        if (!(nu_ >= 0.0 && nu_ < 0.5)) throw std::invalid_argument("error_rate must be in [0, 1/2)");
        n_ = seg.size();
        if (variant.ndim() != 2 || variant.shape(0) != n_ || total.ndim() != 2 || total.shape(0) != n_ || cluster.size() != n_)
            throw std::invalid_argument("variant and total must be (SNVs x samples), cluster one entry per SNV");
        P_ = variant.shape(1);
        if (P_ == 0) throw std::invalid_argument("variant and total need at least one sample");
        if (total.shape(1) != P_ || static_cast<int>(calls_.size()) != P_ || static_cast<int>(chat_.size()) != P_ || static_cast<int>(weight_.size()) != P_)
            throw std::invalid_argument("every input needs one entry per sample");
        S_ = calls_[0].size();
        for (int p = 0; p < P_; ++p)
            if (static_cast<int>(calls_[p].size()) != S_ || static_cast<int>(chat_[p].size()) != S_ || static_cast<int>(weight_[p].size()) != S_)
                throw std::invalid_argument("calls, mean_copy_number and segment_weight need one entry per segment in every sample");
        for (int i = 0; i < n_; ++i) {
            if (seg.data()[i] < 0 || seg.data()[i] >= S_)
                throw std::invalid_argument("segment " + std::to_string(seg.data()[i]) + " of SNV " + std::to_string(i) + " is out of range");
            if (cluster.data()[i] < 0)
                throw std::invalid_argument("cluster " + std::to_string(cluster.data()[i]) + " of SNV " + std::to_string(i) + " is negative");
        }
        if (cn_loss != "fractions" && cn_loss != "gaussian") throw std::invalid_argument("cn_loss must be 'fractions' or 'gaussian'");
        gauss_ = cn_loss == "gaussian";
        if (gauss_) set_copy_numbers(copy_numbers);
        seg_.assign(seg.data(), seg.data() + n_);
        V_.assign(P_, std::vector<double>(n_));
        D_.assign(P_, std::vector<double>(n_));
        for (int i = 0; i < n_; ++i)
            for (int p = 0; p < P_; ++p) {
                V_[p][i] = variant.data()[i * P_ + p];
                D_[p][i] = total.data()[i * P_ + p];
                if (!(V_[p][i] >= 0.0 && V_[p][i] <= D_[p][i] && std::isfinite(D_[p][i])))
                    throw std::invalid_argument("reads must satisfy 0 <= variant <= total (finite)");
            }
        int C = 0;
        for (int i = 0; i < n_; ++i) C = std::max(C, cluster.data()[i] + 1);
        groups_.assign(C, std::vector<std::vector<int>>(S_));
        for (int i = 0; i < n_; ++i) groups_[cluster.data()[i]][seg_[i]].push_back(i);
        // reads of every group's SNVs, contiguous (SNV-major, then sample): the multiplicity choice reads them in order
        gv_.assign(C, std::vector<std::vector<double>>(S_));
        gr_.assign(C, std::vector<std::vector<double>>(S_));
        for (int c = 0; c < C; ++c)
            for (int s = 0; s < S_; ++s) {
                const auto& idx = groups_[c][s];
                gv_[c][s].resize(idx.size() * P_);
                gr_[c][s].resize(idx.size() * P_);
                for (size_t q = 0; q < idx.size(); ++q)
                    for (int p = 0; p < P_; ++p) {
                        gv_[c][s][q * P_ + p] = V_[p][idx[q]];
                        gr_[c][s][q * P_ + p] = D_[p][idx[q]] - V_[p][idx[q]];
                    }
            }
    }

    // (parent, clusters, copy-number events, doubling flags)
    using TreeArg = std::tuple<std::vector<int>, std::vector<std::vector<int>>, std::vector<std::vector<std::tuple<int, int, int>>>,
                               std::vector<int>>;

    // Scores trees (each (parent, clusters, cn)) from usages u0 (each P x k).
    py::tuple score(const std::vector<TreeArg>& trees,
                    const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& u0, int rounds,
                    int max_iterations, bool multiplicities) {
        std::vector<Tree> ts;
        std::vector<std::vector<std::vector<double>>> us;
        read_trees(trees, u0, ts, us);
        const int T = ts.size();
        std::vector<Result> res(T);
        run(ts, us, rounds, max_iterations, {}, {}, 0, multiplicities, res, nullptr);
        py::array_t<double> loss(T), lower(T);
        py::list u;
        fill_common(ts, us, res, loss, lower, u);
        if (!multiplicities) return py::make_tuple(loss, lower, u);
        return py::make_tuple(loss, lower, u, multiplicities_of(ts, res));
    }

    // score with the options of a search: states (None or, per tree, None or a State of an earlier score_ex of
    // the same tree) to start from; kappa (None or, per tree, None or one value per sample; NaN or <= 0:
    // predicted) instead of the prediction; keep_states: the final states of the keep_states trees of lowest
    // loss (ties by index) are returned. Returns dict(loss, lower, u, kappa (T x P, of the last solve), states
    // (per tree, a State or None)[, M]).
    py::dict score_ex(const std::vector<TreeArg>& trees,
                      const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& u0, int rounds,
                      int max_iterations, py::object states, py::object kappa, int keep_states, bool multiplicities) {
        std::vector<Tree> ts;
        std::vector<std::vector<std::vector<double>>> us;
        read_trees(trees, u0, ts, us);
        const int T = ts.size();
        std::vector<std::shared_ptr<const TreeState>> init;
        if (!states.is_none()) {
            auto lst = states.cast<py::list>();
            if (static_cast<int>(lst.size()) != T) throw std::invalid_argument("states: one entry per tree");
            init.resize(T);
            for (int t = 0; t < T; ++t)
                if (!lst[t].is_none()) init[t] = lst[t].cast<std::shared_ptr<TreeState>>();
        }
        std::vector<std::vector<double>> kin;
        if (!kappa.is_none()) {
            auto lst = kappa.cast<py::list>();
            if (static_cast<int>(lst.size()) != T) throw std::invalid_argument("kappa: one entry per tree");
            kin.resize(T);
            for (int t = 0; t < T; ++t) {
                if (lst[t].is_none()) continue;
                kin[t] = lst[t].cast<std::vector<double>>();
                if (static_cast<int>(kin[t].size()) != P_) throw std::invalid_argument("kappa: one value per sample");
            }
        }
        std::vector<Result> res(T);
        std::vector<std::shared_ptr<TreeState>> out(T);
        run(ts, us, rounds, max_iterations, init, kin, keep_states, multiplicities, res, &out);
        py::array_t<double> loss(T), lower(T);
        py::list u;
        fill_common(ts, us, res, loss, lower, u);
        py::array_t<double> ka({T, P_});
        for (int t = 0; t < T; ++t)
            for (int p = 0; p < P_; ++p)
                ka.mutable_data()[t * P_ + p] = res[t].kappa.empty() ? std::numeric_limits<double>::quiet_NaN() : res[t].kappa[p];
        py::array_t<long> its(T), sol(T);
        for (int t = 0; t < T; ++t) {
            its.mutable_data()[t] = res[t].iterations;
            sol.mutable_data()[t] = res[t].solves;
        }
        py::list st;
        for (int t = 0; t < T; ++t) {
            if (out[t]) st.append(py::cast(out[t])); else st.append(py::none());
        }
        py::dict d;
        d["loss"] = loss;
        d["lower"] = lower;
        d["u"] = u;
        d["kappa"] = ka;
        d["states"] = st;
        d["iterations"] = its;
        d["solves"] = sol;
        if (multiplicities) d["M"] = multiplicities_of(ts, res);
        return d;
    }

    // seconds spent in score_one, summed over threads: states, option tables and priors, missing-state terms,
    // multiplicity choice, omega update, row building (merge, keys), per-sample instance and warm-state setup,
    // fastppm-CN solve, state keeping, rest
    // option cache: on/off, the number of entries at which it is cleared; returns (hits, misses, entries)
    py::tuple set_option_cache(bool on, long size) {
        std::lock_guard<std::mutex> lock(oc_mutex_);
        option_cache_ = on;
        option_cache_size_ = std::max(1L, size);
        oc_.clear();
        return py::make_tuple(oc_hits_, oc_misses_, oc_.size());
    }
    py::tuple option_cache_stats() {
        std::lock_guard<std::mutex> lock(oc_mutex_);
        return py::make_tuple(oc_hits_, oc_misses_, oc_.size());
    }

    py::dict timers(bool reset) {
        static const char* names[NT] = {"states", "options", "missing", "choose", "omega", "rows", "instance", "solve", "keep", "rest", "solve_setup"};
        py::dict d;
        for (int j = 0; j < NT; ++j) {
            d[names[j]] = tm_[j].load() * 1e-9;
            if (reset) tm_[j] = 0;
        }
        return d;
    }

    // ------------------------------------------------------------ segment step (fixed usages)
    //
    // At fixed usages u (all samples), the loss of a tree is a sum over the segments s of the segment loss L_s:
    // the SNV row losses of the SNVs on s (fastppm-CN's row loss at y = m(x, i) . u_p, every sample), the squared
    // error of the state fractions of s (states of the tree on s and called states that no clone has; with cn_loss
    // "gaussian" instead sum_p 1/2 r_sp^T V_sp^-1 r_sp on the observed mean copy numbers, frac_loss), and (prior
    // "copy") -sum log prior(M_i) over the SNVs on s and -alpha sum log omega over the groups (c, s). No term of
    // the loss is left outside the segments. A copy-number event on s changes only L_s.
    //
    // The multiplicities of the SNVs on s are chosen at u as score_one chooses them (MAP with the prior), with the
    // SNV birth weights omega of the groups (c, s) refitted at u as a score refits them: from the uniform start, up to
    // `rounds` times (choose M, omega_step) or until no multiplicity changes. Given M (and omega), L_s is evaluated
    // at them instead.

    // L_s of every segment at fixed u (P x k). M: None or (SNVs x clones), the multiplicities to evaluate; omega:
    // None or {(c, s): omega_before} of every group whose edge changes its segment (needed with M and the prior).
    py::array_t<double> segment_losses(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                                       int rounds, py::object M, py::object omega) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const int k = tr.parent.size();
        std::vector<std::vector<int>> Mg;
        if (!M.is_none()) {
            auto a = M.cast<py::array_t<int, py::array::c_style | py::array::forcecast>>();
            if (a.ndim() != 2 || a.shape(0) != n_ || a.shape(1) != k) throw std::invalid_argument("M must be (SNVs x clones)");
            Mg.assign(n_, std::vector<int>(k));
            for (int i = 0; i < n_; ++i)
                for (int v = 0; v < k; ++v) Mg[i][v] = a.data()[i * k + v];
        }
        Omega om;
        if (!omega.is_none()) om = omega_arg(omega);
        if (!Mg.empty() && prior_ && omega.is_none()) throw std::invalid_argument("with M and the prior, omega is needed");
        const SegTree ctx = seg_tree(tr);
        std::vector<double> out(S_);
        parallel_for(S_, [&](int s) {
            out[s] = seg_loss(tr, ctx, s, seg_config(tr, s), uu, rounds, Mg.empty() ? nullptr : &Mg, Mg.empty() ? nullptr : &om);
        });
        py::array_t<double> a(S_);
        std::copy(out.begin(), out.end(), a.mutable_data());
        return a;
    }

    // L_s of many (tree, u, s) at fixed u, multiplicities and omega fitted at u (in parallel over the items): the
    // pre-screen of growth extensions whose new clone carries a lone copy-number event on s, whose other segment
    // losses equal those of the tree extended at its usages.
    py::array_t<double> segment_loss_batch(const std::vector<TreeArg>& trees,
                                           const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& u,
                                           const std::vector<int>& segs, int rounds) {
        std::vector<Tree> ts;
        std::vector<std::vector<std::vector<double>>> us;
        read_trees(trees, u, ts, us);
        const int T = ts.size();
        if (static_cast<int>(segs.size()) != T) throw std::invalid_argument("segs: one segment per tree");
        for (int s : segs)
            if (s < 0 || s >= S_) throw std::invalid_argument("segs: segment out of range");
        std::vector<double> out(T);
        parallel_for(T, [&](int t) {
            const SegTree ctx = seg_tree(ts[t]);
            out[t] = seg_loss(ts[t], ctx, segs[t], seg_config(ts[t], segs[t]), us[t], rounds);
        });
        py::array_t<double> a(T);
        std::copy(out.begin(), out.end(), a.mutable_data());
        return a;
    }

    // L_c of every cluster at fixed u: the loss of its SNVs (rows and prior, summed over its groups (c, s)); 0 for a
    // cluster not on the tree. The loss at u is sum_c L_c plus the state-fraction terms. M, omega: as segment_losses.
    py::array_t<double> cluster_losses(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                                       int rounds, py::object M, py::object omega) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const int k = tr.parent.size(), C = groups_.size();
        std::vector<std::vector<int>> Mg;
        if (!M.is_none()) {
            auto a = M.cast<py::array_t<int, py::array::c_style | py::array::forcecast>>();
            if (a.ndim() != 2 || a.shape(0) != n_ || a.shape(1) != k) throw std::invalid_argument("M must be (SNVs x clones)");
            Mg.assign(n_, std::vector<int>(k));
            for (int i = 0; i < n_; ++i)
                for (int v = 0; v < k; ++v) Mg[i][v] = a.data()[i * k + v];
        }
        Omega om;
        if (!omega.is_none()) om = omega_arg(omega);
        if (!Mg.empty() && prior_ && omega.is_none()) throw std::invalid_argument("with M and the prior, omega is needed");
        const SegTree ctx = seg_tree(tr);
        std::vector<std::vector<State>> st;
        std::vector<std::vector<char>> change;
        all_states(tr, ctx, st, change);
        std::vector<int> home(C, -1);
        for (int v = 1; v < k; ++v)
            for (int cl : tr.clusters[v]) home.at(cl) = v;
        std::vector<double> out(C, 0.0);
        parallel_for(C, [&](int cl) {
            if (home[cl] >= 0)
                out[cl] = cluster_loss(tr, ctx, st, change, cl, home[cl], uu, rounds, Mg.empty() ? nullptr : &Mg,
                                       Mg.empty() ? nullptr : &om);
        });
        py::array_t<double> a(C);
        std::copy(out.begin(), out.end(), a.mutable_data());
        return a;
    }

    // One pass of the cluster step at fixed u: for every cluster c on the tree (in parallel), L_c at every other
    // non-root clone, if c's clone keeps another event (a cluster, a copy-number event or a doubling) and c has SNVs.
    // Returns [(c, clone of c, L_c there, best L_c, its clone or -1 when no target lowers L_c), ...].
    py::list cluster_pass(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u, int rounds) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const int k = tr.parent.size(), C = groups_.size();
        const SegTree ctx = seg_tree(tr);
        std::vector<std::vector<State>> st;
        std::vector<std::vector<char>> change;
        all_states(tr, ctx, st, change);
        std::vector<int> home(C, -1);
        for (int v = 1; v < k; ++v)
            for (int cl : tr.clusters[v]) home.at(cl) = v;
        std::vector<double> base(C, INF), best(C, INF);
        std::vector<int> target(C, -1);
        parallel_for(C, [&](int cl) {
            const int w = home[cl];
            if (w < 0) return;
            base[cl] = best[cl] = cluster_loss(tr, ctx, st, change, cl, w, uu, rounds);
            bool has = false;
            for (int s = 0; s < S_ && !has; ++s) has = !groups_[cl][s].empty();
            const bool movable = tr.clusters[w].size() > 1 || !tr.cn[w].empty() || tr.dbl[w];
            if (!has || !movable) return;
            const double tol = 1e-12 * std::max(1.0, std::abs(base[cl]));
            for (int x = 1; x < k; ++x) {
                if (x == w) continue;
                const double L = cluster_loss(tr, ctx, st, change, cl, x, uu, rounds);
                if (L < best[cl] - tol) {
                    best[cl] = L;
                    target[cl] = x;
                }
            }
        });
        py::list out;
        for (int cl = 0; cl < C; ++cl)
            if (home[cl] >= 0) out.append(py::make_tuple(cl, home[cl], base[cl], best[cl], target[cl]));
        return out;
    }

    // The pre-screen of the growth extensions whose new clone carries a lone copy-number event, without building them
    // in Python. items: (s, x, y, from, region) per event (s, (x, y)): from the clone that carries it in the tree (it
    // is moved; -1: not in the tree), region the clone of the doubling whose region the new clone must lie in (-1:
    // above every doubling) or -2 (anywhere). The extensions are those of Tree.remove + Tree.expand (new clone k: a
    // leaf under every clone p, or splitting every edge p -> v; in that order), skipped when the event is its clone's
    // only event (moving it does not add a clone), kept when valid on s (the other segments keep their validity). At
    // the usages of expand (a leaf takes half of u_p, a split clone 0) and, for every share a in `shares`, with the new
    // clone taking a of u_p + u_new and p the rest, L_s is computed (multiplicities and omega fitted at u); the least
    // over the shares is returned with its share. Returns [(item, kind 0 leaf / 1 split, p, v, L_s, share), ...] in
    // the order of the items and of expand's targets.
    py::list prescreen_extensions(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                                  const std::vector<std::tuple<int, int, int, int, int>>& items, const std::vector<double>& shares,
                                  bool expand_share, int rounds) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const int k = tr.parent.size(), I = items.size();
        const SegTree ctx = seg_tree(tr);
        // prior "transition": the new clone's terms on the other segments (it has its parent's states there) and its
        // doubling term, so that base L_s - L is the whole gain at those usages
        std::vector<std::vector<State>> st_all;
        std::vector<double> nc(k, 0.0);
        if (tprior_) {
            std::vector<std::vector<char>> ch_all;
            all_states(tr, ctx, st_all, ch_all);
            for (int p = 0; p < k; ++p) {
                for (int s = 0; s < S_; ++s) nc[p] += edge_nlq(st_all[s][p], st_all[s][p]);
                if (ctx.region[p] < 0) nc[p] += -std::log(1.0 - tp_gd_);
            }
        }
        struct Out { int item, kind, p, v; double L, a; };
        std::vector<std::vector<Out>> res(I);
        parallel_for(I, [&](int it) {
            auto [s, x, y, from, region] = items[it];
            if (s < 0 || s >= S_) throw std::invalid_argument("prescreen: segment out of range");
            std::vector<State> ev = seg_config(tr, s);
            if (from >= k) throw std::invalid_argument("prescreen: clone `from` out of range");
            if (from >= 0) {
                if (ev[from] != State{x, y}) throw std::invalid_argument("prescreen: the event is not on clone `from`");
                const int others = static_cast<int>(tr.clusters[from].size()) + static_cast<int>(tr.cn[from].size()) - 1 + (tr.dbl[from] ? 1 : 0);
                if (others == 0) return;  // its clone would be contracted
                ev[from] = {-1, -1};
            }
            // the extended tree: clone k appended (parent and children set per target)
            Tree ext{tr.parent, tr.clusters, {}, tr.dbl};
            ext.parent.push_back(0);
            ext.clusters.push_back({});
            ext.dbl.push_back(0);
            ext.cn.assign(k + 1, {});
            std::vector<State> ev2(ev);
            ev2.push_back({x, y});
            std::vector<State> st;
            std::vector<char> change;
            std::vector<std::vector<double>> u2(P_, std::vector<double>(k + 1));
            auto target = [&](int kind, int p, int v) {
                if (region != -2 && ctx.region[p] != region) return;
                ext.parent[k] = p;
                if (kind == 1) ext.parent[v] = k;
                const SegTree c2 = seg_tree(ext);
                seg_states(ext, c2, ev2, st, change);
                if (seg_valid(ext, c2, ev2, st)) {
                    double best = INF, ba = 0.0;
                    bool first = true;
                    auto eval = [&](double a, bool exp) {
                        for (int q = 0; q < P_; ++q) {
                            std::copy(uu[q].begin(), uu[q].end(), u2[q].begin());
                            if (exp) {  // as Tree.expand_at
                                if (kind == 0) { u2[q][k] = uu[q][p] / 2; u2[q][p] = uu[q][p] / 2; }
                                else u2[q][k] = 0.0;
                            } else {
                                double tot = kind == 0 ? uu[q][p] / 2 + uu[q][p] / 2 : uu[q][p] + 0.0;
                                u2[q][k] = a * tot;
                                u2[q][p] = (1.0 - a) * tot;
                            }
                        }
                        double L = seg_loss(ext, c2, s, ev2, u2, rounds);
                        if (tprior_) L += nc[p] - edge_nlq(st_all[s][p], st_all[s][p]);
                        if (first || L < best) {  // the first least (np.argmin)
                            best = L;
                            ba = exp ? -1.0 : a;
                            first = false;
                        }
                    };
                    if (expand_share) eval(0.0, true);
                    for (double a : shares) eval(a, false);
                    res[it].push_back({it, kind, p, v, best, ba});
                }
                if (kind == 1) ext.parent[v] = tr.parent[v];
            };
            for (int p = 0; p < k; ++p) {
                target(0, p, -1);
                for (int v : ctx.ch[p]) target(1, p, v);
            }
        });
        py::list out;
        for (int it = 0; it < I; ++it)
            for (const Out& o : res[it]) out.append(py::make_tuple(o.item, o.kind, o.p, o.v, o.L, o.a));
        return out;
    }

    // The pre-screen of the growth extensions whose new clone carries one SNV cluster: for every cluster c of
    // `clusters` whose clone keeps another event (else moving it does not add a clone), c moved to a new clone k, a
    // leaf under every clone p or splitting every edge p -> v (the order of Tree.expand). The new clone has the
    // states of p and no change on any segment, so at usages where it takes a share of u_p (p the rest) every other
    // cluster's rows and every state fraction keep their loss: only L_c changes. L_c at the usages of expand and/or
    // every share in `shares` (the least, with its share). Returns [(c, kind 0 leaf / 1 split, p, v, L_c, share
    // (-1: expand)), ...] in the order of `clusters` and of the targets.
    py::list prescreen_cluster_extensions(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                                          const std::vector<int>& clusters, const std::vector<double>& shares, bool expand_share,
                                          int rounds) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const int k = tr.parent.size(), C = groups_.size();
        const SegTree ctx = seg_tree(tr);
        std::vector<std::vector<State>> st;
        std::vector<std::vector<char>> change;
        all_states(tr, ctx, st, change);
        std::vector<int> home(C, -1);
        for (int v = 1; v < k; ++v)
            for (int cl : tr.clusters[v]) home.at(cl) = v;
        // prior "transition": the new clone's terms (its parent's states on every segment) and its doubling term
        std::vector<double> nc(k, 0.0);
        if (tprior_)
            for (int p = 0; p < k; ++p) {
                for (int s = 0; s < S_; ++s) nc[p] += edge_nlq(st[s][p], st[s][p]);
                if (ctx.region[p] < 0) nc[p] += -std::log(1.0 - tp_gd_);
            }
        struct Job { int cl, kind, p, v; };
        std::vector<Job> jobs;
        for (int cl : clusters) {
            if (cl < 0 || cl >= C || home[cl] < 0) throw std::invalid_argument("prescreen: cluster not on the tree");
            const int w = home[cl];
            if (tr.clusters[w].size() + tr.cn[w].size() + (tr.dbl[w] ? 1 : 0) <= 1) continue;
            for (int p = 0; p < k; ++p) {
                jobs.push_back({cl, 0, p, -1});
                for (int v : ctx.ch[p]) jobs.push_back({cl, 1, p, v});
            }
        }
        const int J = jobs.size();
        std::vector<double> L(J), A(J);
        parallel_for(J, [&](int j) {
            const Job& jb = jobs[j];
            Tree ext{tr.parent, tr.clusters, {}, tr.dbl};
            ext.clusters[home[jb.cl]].erase(std::find(ext.clusters[home[jb.cl]].begin(), ext.clusters[home[jb.cl]].end(), jb.cl));
            ext.parent.push_back(jb.p);
            ext.clusters.push_back({jb.cl});
            ext.dbl.push_back(0);
            ext.cn.assign(k + 1, {});
            if (jb.kind == 1) ext.parent[jb.v] = k;
            const SegTree c2 = seg_tree(ext);
            std::vector<std::vector<double>> u2(P_, std::vector<double>(k + 1));
            double best = INF, ba = 0.0;
            bool first = true;
            auto eval = [&](double a, bool exp) {
                for (int q = 0; q < P_; ++q) {
                    std::copy(uu[q].begin(), uu[q].end(), u2[q].begin());
                    if (exp) {  // as Tree.expand_at
                        if (jb.kind == 0) { u2[q][k] = uu[q][jb.p] / 2; u2[q][jb.p] = uu[q][jb.p] / 2; }
                        else u2[q][k] = 0.0;
                    } else {
                        const double tot = jb.kind == 0 ? uu[q][jb.p] / 2 + uu[q][jb.p] / 2 : uu[q][jb.p] + 0.0;
                        u2[q][k] = a * tot;
                        u2[q][jb.p] = (1.0 - a) * tot;
                    }
                }
                double x = 0.0;
                std::vector<State> s2;
                std::vector<char> ch2;
                for (int s = 0; s < S_ && std::isfinite(x); ++s) {
                    if (groups_[jb.cl][s].empty()) continue;
                    s2 = st[s];
                    s2.push_back(st[s][jb.p]);
                    ch2 = change[s];
                    ch2.push_back(0);
                    x += group_loss(ext, c2, s2, ch2, k, jb.cl, s, u2, rounds);
                }
                if (!std::isfinite(x)) x = INF;
                if (tprior_) x += nc[jb.p];
                if (first || x < best) {
                    best = x;
                    ba = exp ? -1.0 : a;
                    first = false;
                }
            };
            if (expand_share) eval(0.0, true);
            for (double a : shares) eval(a, false);
            L[j] = best;
            A[j] = ba;
        });
        py::list out;
        for (int j = 0; j < J; ++j) out.append(py::make_tuple(jobs[j].cl, jobs[j].kind, jobs[j].p, jobs[j].v, L[j], A[j]));
        return out;
    }

    // One pass of the segment step at fixed u: for every segment s independently (in parallel), the best of the
    // moves of the copy-number events of s (move one event to another clone, drop one, change the state of one, add
    // one state of add_states[s] not yet an event of the target's region) is applied while it lowers L_s, at most
    // max_moves times. An event leaves a clone only if the clone keeps another event (a cluster, or a copy-number
    // event on another segment), so the clones stay; every result passes the validity rules on s (no event on a
    // doubling edge, a change at every event, no regained allele, each (s, B) once per region). Returns, per
    // segment, (s, L_s before, L_s after, moves, [(clone, x, y), ...] the events of s after).
    py::list segment_pass(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                          const std::vector<std::vector<std::pair<int, int>>>& add_states, int rounds, int max_moves) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        if (static_cast<int>(add_states.size()) != S_) throw std::invalid_argument("add_states: one list per segment");
        const SegTree ctx = seg_tree(tr);
        std::vector<SegResult> res(S_);
        parallel_for(S_, [&](int s) { res[s] = seg_search(tr, ctx, s, uu, add_states[s], rounds, max_moves); });
        py::list out;
        for (int s = 0; s < S_; ++s) {
            py::list ev;
            for (int v = 0; v < ctx.k; ++v)
                if (res[s].ev[v].first >= 0) ev.append(py::make_tuple(v, res[s].ev[v].first, res[s].ev[v].second));
            out.append(py::make_tuple(s, res[s].base, res[s].best, res[s].moves, ev));
        }
        return out;
    }

    // recurrence on: a copy-number state may be set by several events of one segment (anywhere in the tree); off: each
    // (s, B) at most once per region (the default)
    void set_recurrence(bool on) { recurrence_ = on; }
    bool recurrence() const { return recurrence_; }
    // doubling_events on: a copy-number event may lie on a doubling edge (it acts after the doubling); the segment and
    // budget moves then place events on doubling edges like on any other edge
    void set_doubling_events(bool on) { doubling_events_ = on; }
    bool doubling_events() const { return doubling_events_; }

    // One pass of the segment step under a budget of events, at fixed u, for every segment s (in parallel):
    //   1. count-neutral moves (move one event of s to a clone without an event on s, change the state of one to a
    //      state of add_states[s] or a state on s), the best applied while it lowers L_s, at most max_moves times;
    //      the states on s: those set by events of s, or (wide_states) the states of every clone on s, which adds (1, 1)
    //      (a return to the normal state) and the states reached by a doubling;
    //   2. from there, the add sequence: the best add of an event (s, B) on a clone w without an event on s, B a state of
    //      add_states[s] not on s (every w, L_s computed) or a state on s (a parallel event: every (B, w) pre-screened by
    //      the state-fraction term of L_s alone, the best m computed), applied, then the next, up to add_seq adds;
    //   3. from the result of 1, the removal sequence: the least L_s over dropping one event of s and merging two events
    //      of s with one state into one at their lowest common ancestor (not the root, not a doubling edge, without an
    //      event on s), applied, then the next, up to rm_seq removals.
    // An event leaves a clone only if the clone keeps another event, unless allow_empty. Every result passes seg_valid.
    // Returns per segment (s, L_s, L_s after 1, moves of 1, events after 1, [(L_s, kind, events)] of 2,
    // [(L_s, kind, events)] of 3, parallel adds pre-screened, parallel adds computed); events as [(clone, x, y), ...].
    py::list segment_budget_pass(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                                 const std::vector<std::vector<std::pair<int, int>>>& add_states, int rounds, int max_moves,
                                 int m, bool allow_empty, int add_seq, int rm_seq, bool wide_states) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        if (static_cast<int>(add_states.size()) != S_) throw std::invalid_argument("add_states: one list per segment");
        const SegTree ctx = seg_tree(tr);
        std::vector<BudgetSeg> res(S_);
        parallel_for(S_, [&](int s) { res[s] = seg_budget(tr, ctx, s, uu, add_states[s], rounds, max_moves, m, allow_empty, add_seq, rm_seq, wide_states); });
        auto evl = [&](const std::vector<State>& ev) {
            py::list l;
            for (int v = 0; v < ctx.k; ++v)
                if (ev[v].first >= 0) l.append(py::make_tuple(v, ev[v].first, ev[v].second));
            return l;
        };
        py::list out;
        for (int s = 0; s < S_; ++s) {
            const BudgetSeg& b = res[s];
            py::list ad, rm;
            for (size_t j = 0; j < b.add_L.size(); ++j) ad.append(py::make_tuple(b.add_L[j], b.add_kind[j], evl(b.add_ev[j])));
            for (size_t j = 0; j < b.rm_L.size(); ++j) rm.append(py::make_tuple(b.rm_L[j], b.rm_kind[j], evl(b.rm_ev[j])));
            out.append(py::make_tuple(s, b.base, b.neutral, b.moves, evl(b.ev), ad, rm, b.screened, b.evaluated));
        }
        return out;
    }

    // The transition prior (prior "transition"): on, and its parameters (gamma_plus, gamma_minus, xi, gamma_d). The
    // parameters are kept when it is switched off (log_prior still uses them).
    void set_transition(bool on, double gp, double gm, double xi, double gd) {
        if (!(gp > 0.0 && gm > 0.0 && gp + gm < 1.0 && xi > 0.0 && xi < 1.0 && gd > 0.0 && gd < 1.0))
            throw std::invalid_argument("transition: need gamma_plus, gamma_minus > 0, gamma_plus + gamma_minus < 1, 0 < xi < 1, 0 < gamma_d < 1");
        tp_gp_ = gp;
        tp_gm_ = gm;
        tp_xi_ = xi;
        tp_gd_ = gd;
        tp_set_ = true;
        tprior_ = on;
        tp_nlq_.assign(TP_N * TP_N, 0.0);
        for (int a = 0; a < TP_N; ++a)
            for (int a2 = 0; a2 < TP_N; ++a2) tp_nlq_[a * TP_N + a2] = nlq_direct(a, a2);
    }
    py::tuple transition_params() const { return py::make_tuple(tprior_, tp_gp_, tp_gm_, tp_xi_, tp_gd_); }

    // log P of a tree under the transition parameters (set_transition): (log P_s of every segment, the doubling term);
    // log P = sum_s log P_s + the doubling term. The score adds -log P with prior "transition".
    py::tuple log_prior(const TreeArg& tree) const {
        if (!tp_set_) throw std::invalid_argument("log_prior: set_transition first");
        auto& [par, cl, cn, db] = tree;
        const Tree tr{par, cl, cn, db};
        check_tree(tr);
        const SegTree ctx = seg_tree(tr);
        std::vector<std::vector<State>> st;
        std::vector<std::vector<char>> change;
        all_states(tr, ctx, st, change);
        py::array_t<double> a(S_);
        for (int s = 0; s < S_; ++s) a.mutable_data()[s] = -seg_nlp(tr, ctx.k, st[s]);
        return py::make_tuple(a, -dbl_nlp(tr, ctx.region));
    }

    // One pass of the segment step under the transition prior at fixed u, for every segment s (in parallel): the best
    // move by L_s (with -log P_s) among moving one copy-number event of s to a clone without an event on s, changing its
    // state, adding one (a state of add_states[s] not on s on every clone without an event on s, all computed; a state
    // on s, every (B, w) pre-screened by the copy-number term plus -log P_s and the best m computed), dropping one, and
    // merging two of one state into one at their lowest common ancestor; applied while it lowers L_s, at most
    // max_moves times. The enumeration is that of segment_budget_pass without the allocation across segments. An event
    // leaves a clone only if the clone keeps another event. Returns [(s, L_s before, L_s after, moves, events after)].
    py::list segment_tm_pass(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u,
                             const std::vector<std::vector<std::pair<int, int>>>& add_states, int rounds, int max_moves,
                             int m, bool wide_states) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        if (static_cast<int>(add_states.size()) != S_) throw std::invalid_argument("add_states: one list per segment");
        const SegTree ctx = seg_tree(tr);
        std::vector<SegResult> res(S_);
        parallel_for(S_, [&](int s) { res[s] = seg_tm(tr, ctx, s, uu, add_states[s], rounds, max_moves, m, wide_states); });
        py::list out;
        for (int s = 0; s < S_; ++s) {
            py::list ev;
            for (int v = 0; v < ctx.k; ++v)
                if (res[s].ev[v].first >= 0) ev.append(py::make_tuple(v, res[s].ev[v].first, res[s].ev[v].second));
            out.append(py::make_tuple(s, res[s].base, res[s].best, res[s].moves, ev));
        }
        return out;
    }

    // Per tree, the sum over the segments of the gain of segment_tm_pass at its usages (L_s before - L_s after of the
    // segments with a move), computed in parallel over the (tree, segment) pairs.
    py::array_t<double> segment_tm_gains(const std::vector<TreeArg>& trees,
                                         const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& u,
                                         const std::vector<std::vector<std::pair<int, int>>>& add_states, int rounds, int max_moves,
                                         int m, bool wide_states) {
        std::vector<Tree> ts;
        std::vector<std::vector<std::vector<double>>> us;
        read_trees(trees, u, ts, us);
        if (static_cast<int>(add_states.size()) != S_) throw std::invalid_argument("add_states: one list per segment");
        const int T = ts.size();
        std::vector<SegTree> ctx;
        for (const Tree& tr : ts) ctx.push_back(seg_tree(tr));
        std::vector<double> gain(static_cast<size_t>(T) * S_, 0.0);
        parallel_for(T * S_, [&](int j) {
            const int t = j / S_, s = j % S_;
            const SegResult r = seg_tm(ts[t], ctx[t], s, us[t], add_states[s], rounds, max_moves, m, wide_states);
            if (r.moves > 0) gain[j] = r.base - r.best;
        });
        py::array_t<double> out(T);
        for (int t = 0; t < T; ++t) {
            double x = 0.0;
            for (int s = 0; s < S_; ++s) x += gain[static_cast<size_t>(t) * S_ + s];
            out.mutable_data()[t] = x;
        }
        return out;
    }

    // The state-fraction term of L_s for every segment at fixed u (the part of L_s without SNVs).
    std::string cn_loss_name() const { return gauss_ ? "gaussian" : "fractions"; }

    py::array_t<double> frac_losses(const TreeArg& tree, py::array_t<double, py::array::c_style | py::array::forcecast> u) {
        Tree tr;
        std::vector<std::vector<double>> uu;
        read_one(tree, u, tr, uu);
        const SegTree ctx = seg_tree(tr);
        py::array_t<double> a(S_);
        std::vector<State> st;
        std::vector<char> change;
        for (int s = 0; s < S_; ++s) {
            seg_states(tr, ctx, seg_config(tr, s), st, change);
            a.mutable_data()[s] = frac_loss(s, st, uu);
        }
        return a;
    }

private:
    int n_, P_, S_;
    std::vector<int> seg_;
    std::vector<std::vector<double>> V_, D_;                  // [p][i], read counts (integers, or effective counts k v, k d)
    std::vector<std::vector<std::vector<int>>> groups_;       // [cluster][segment] -> SNVs
    std::vector<std::vector<std::vector<double>>> gv_, gr_;   // [cluster][segment] -> v, d - v of its SNVs (q * P + p)
    std::vector<std::vector<std::vector<Call>>> calls_;       // [p][s]
    std::vector<std::vector<double>> chat_, weight_;          // [p][s]
    // cn_loss "gaussian": the observed mean copy numbers (hat c^a_sp, hat c^b_sp) and W_sp (row-major 2 x 2, upper
    // triangular) with V_sp^-1 = W^T W; chat_ is then hat c^a + hat c^b
    bool gauss_ = false;
    std::vector<std::vector<double>> ca_, cb_;                // [p][s]
    std::vector<std::vector<std::array<double, 4>>> W_;       // [p][s]
    double kappa_, eps_;
    int threads_, cap_;
    bool prior_;
    double alpha_;
    bool merge_rows_, warm_state_, merge_clip_;
    double nu_;                                               // read-error rate (0: the binomial loss)
    bool vcap_;                                               // vaf_cap: the variant term held above t = 1 - nu
    // the variant term's argument t = nu + (1 - 2 nu) x, held at 1 - nu with the cap (nu > 0)
    double t_var(double t) const { return vcap_ ? std::min(t, 1.0 - nu_) : t; }
    // beta-binomial precision zeta_p of the SNV rows of every sample (set_precision; empty: +inf everywhere, the binomial
    // or read-error loss, bit-identical). bb_: some sample has a finite precision (<= kMaxPrecision).
    std::vector<double> prec_;
    bool bb_ = false;
    bool bbp(int p) const { return bb_ && prec_[p] <= CopyNumberADMM::kMaxPrecision; }
    // the SNV row loss of fastppm-CN at the VAF x = y / hat c in sample p with a finite precision (bbp(p)):
    // CopyNumberADMM::snv_row_loss with error rate nu and tangent point tau = nu (the solves' Instance::error_rate {nu},
    // error_threshold empty); with nu = 0, tau = 0 and +inf outside [0, 1]
    double bb_row(double x, double v, double d, int p) const {
        return CopyNumberADMM::snv_row_loss(x, v, d, prec_[p], nu_, nu_, 0, vcap_);
    }
    bool recurrence_ = false;
    bool doubling_events_ = false;                            // copy-number events allowed on a doubling edge                                 // a state may be set by several events of a segment
    // prior "transition" (set_transition; decifer2 docs/methods/transition-matrix.md): -log Q of both copy numbers on
    // every edge enters every segment loss (seg_loss) and every score, the doubling term every score. Off: no change.
    bool tprior_ = false;
    bool tp_set_ = false;
    double tp_gp_ = 0.0, tp_gm_ = 0.0, tp_xi_ = 0.0, tp_gd_ = 0.0;
    static constexpr int TP_CAP = 30, TP_N = 64;              // the cap of Q; table of -log Q(a2 | a) for a, a2 < TP_N
    std::vector<double> tp_nlq_;

    // -log Q(a2 | a) (port of sapling.cn.transition.log_q, negated; +inf where Q is 0)
    double nlq_direct(int a, int a2) const {
        if (a == 0) return a2 == 0 ? 0.0 : INF;
        if (a2 < 0) return INF;
        const double norm = a >= TP_CAP ? std::log(1.0 - tp_gp_) : 0.0;  // no gain possible: the row renormalized
        if (a2 == a) return -std::log(1.0 - tp_gp_ - tp_gm_) + norm;
        if (a2 > a) {
            if (a2 > TP_CAP) return INF;
            const int m = a2 - a;
            return -(std::log(tp_gp_) + std::log(1.0 - tp_xi_) + (m - 1) * std::log(tp_xi_) - std::log(1.0 - std::pow(tp_xi_, TP_CAP - a)));
        }
        const int m = a - a2;
        return -(std::log(tp_gm_) + std::log(1.0 - tp_xi_) + (m - 1) * std::log(tp_xi_) - std::log(1.0 - std::pow(tp_xi_, a))) + norm;
    }
    double nlq(int a, int a2) const {
        if (a >= 0 && a2 >= 0 && a < TP_N && a2 < TP_N) return tp_nlq_[a * TP_N + a2];
        return nlq_direct(a, a2);
    }
    // -log Q of both copy numbers on an edge from (the start) `a` to `b`
    double edge_nlq(const State& a, const State& b) const { return nlq(a.first, b.first) + nlq(a.second, b.second); }
    // -log P_s: -log Q of both copy numbers of one segment on every edge (st: the states of s; the start of the edge
    // into v is t_v times the parent's state)
    double seg_nlp(const Tree& tr, int k, const std::vector<State>& st) const {
        double x = 0.0;
        for (int v = 1; v < k; ++v) {
            const State& a = st[tr.parent[v]];
            const int t = tr.dbl[v] ? 2 : 1;
            x += edge_nlq({t * a.first, t * a.second}, st[v]);
        }
        return x;
    }
    // the doubling term, negated: -log gamma_d on every doubling edge, -log(1 - gamma_d) on every other edge with no
    // doubling on the path from the root to its parent (region: the doubling clone at or above each clone, -1 none)
    double dbl_nlp(const Tree& tr, const std::vector<int>& region) const {
        double x = 0.0;
        for (int v = 1; v < static_cast<int>(tr.parent.size()); ++v)
            if (region[tr.parent[v]] < 0) x += tr.dbl[v] ? -std::log(tp_gd_) : -std::log(1.0 - tp_gd_);
        return x;
    }
    // option tables by key (table_of); cleared when it reaches option_cache_size_ entries
    bool option_cache_ = true;
    long option_cache_size_ = 200000;
    mutable std::mutex oc_mutex_;
    mutable std::unordered_map<std::vector<int>, std::shared_ptr<const OptTable>, VecHash> oc_;
    mutable long oc_hits_ = 0, oc_misses_ = 0;
    // profile timers of score_one (ns, summed over threads): see Scorer.timers
    static constexpr int NT = 11;
    mutable std::atomic<long long> tm_[NT] = {};
    static long long now_ns() {
        return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }

    // copy_numbers: (samples x segments x 5) array of (hat c^a, hat c^b, var_a, var_b, cov_ab); V_sp must be positive
    // definite. W_sp = L^T for the lower Cholesky factor L of V_sp^-1.
    void set_copy_numbers(py::object copy_numbers) {
        if (copy_numbers.is_none()) throw std::invalid_argument("cn_loss 'gaussian' needs copy_numbers");
        auto a = copy_numbers.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>();
        if (a.ndim() != 3 || a.shape(0) != P_ || a.shape(1) != S_ || a.shape(2) != 5)
            throw std::invalid_argument("copy_numbers must be (samples x segments x 5): chat_a, chat_b, var_a, var_b, cov_ab");
        ca_.assign(P_, std::vector<double>(S_));
        cb_.assign(P_, std::vector<double>(S_));
        W_.assign(P_, std::vector<std::array<double, 4>>(S_));
        for (int p = 0; p < P_; ++p)
            for (int s = 0; s < S_; ++s) {
                const double* x = a.data() + (static_cast<size_t>(p) * S_ + s) * 5;
                const double va = x[2], vb = x[3], c = x[4], det = va * vb - c * c;
                if (!(va > 0.0 && vb > 0.0 && det > 0.0) || !std::isfinite(x[0]) || !std::isfinite(x[1]))
                    throw std::invalid_argument("copy_numbers: V_sp must be positive definite and the means finite");
                const double i00 = vb / det, i01 = -c / det, i11 = va / det;  // V^-1
                const double l00 = std::sqrt(i00), l10 = i01 / l00, l11 = std::sqrt(i11 - l10 * l10);
                ca_[p][s] = x[0];
                cb_[p][s] = x[1];
                W_[p][s] = {l00, l10, 0.0, l11};
                chat_[p][s] = x[0] + x[1];
                if (!(chat_[p][s] > 0.0)) throw std::invalid_argument("copy_numbers: hat c^a + hat c^b must be positive");
            }
    }

public:
    // The VAF denominators hat c_sp of every SNV row (samples x segments), replacing those of the constructor (or of
    // copy_numbers with cn_loss "gaussian"; L_s keeps the observed (hat c^a_sp, hat c^b_sp)). Every loss computed after
    // the call uses them (no table caches a denominator).
    void set_chat(py::array_t<double, py::array::c_style | py::array::forcecast> chat) {
        if (chat.ndim() != 2 || chat.shape(0) != P_ || chat.shape(1) != S_)
            throw std::invalid_argument("chat must be (samples x segments)");
        for (int p = 0; p < P_; ++p)
            for (int s = 0; s < S_; ++s) {
                const double x = chat.data()[static_cast<size_t>(p) * S_ + s];
                if (!(x > 0.0) || !std::isfinite(x)) throw std::invalid_argument("chat: every hat c_sp must be positive and finite");
            }
        for (int p = 0; p < P_; ++p)
            for (int s = 0; s < S_; ++s) chat_[p][s] = chat.data()[static_cast<size_t>(p) * S_ + s];
    }

    // The beta-binomial precision zeta_p of the SNV rows of every sample: None (+inf everywhere: the binomial or
    // read-error loss, bit-identical to no call), a number (every sample) or one value per sample; each > 0, +inf (or
    // above kMaxPrecision) keeps that sample's rows binomial. With a finite precision the SNV row loss everywhere (the
    // multiplicity choice, the solves, group_loss and every pass built on it) is fastppm-CN's beta-binomial row loss
    // (Instance::precision), evaluated per SNV (it is not linear in the reads), and merge_rows is off: a sum of
    // beta-binomial counts is not beta-binomial, so every SNV keeps its own row.
    void set_precision(py::object precision) {
        if (precision.is_none()) {
            prec_.clear();
            bb_ = false;
            return;
        }
        std::vector<double> x;
        if (py::isinstance<py::float_>(precision) || py::isinstance<py::int_>(precision)) {
            x.assign(P_, precision.cast<double>());
        } else {
            auto a = precision.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>();
            if (a.ndim() != 1 || a.shape(0) != P_) throw std::invalid_argument("precision must be a number or one value per sample");
            x.assign(a.data(), a.data() + P_);
        }
        bool any = false;
        for (double v : x) {
            if (!(v > 0.0)) throw std::invalid_argument("precision must be positive (+inf: the binomial loss)");
            any = any || v <= CopyNumberADMM::kMaxPrecision;
        }
        prec_ = std::move(x);
        bb_ = any;
        if (!bb_) prec_.clear();
    }

    py::object get_precision() const {
        if (!bb_) return py::none();
        py::array_t<double> out(P_);
        for (int p = 0; p < P_; ++p) out.mutable_data()[p] = prec_[p];
        return out;
    }

    py::array_t<double> get_chat() const {
        py::array_t<double> out({P_, S_});
        for (int p = 0; p < P_; ++p)
            for (int s = 0; s < S_; ++s) out.mutable_data()[static_cast<size_t>(p) * S_ + s] = chat_[p][s];
        return out;
    }

private:

    // the entries of a tree given from Python: sizes, a parent array rooted at 0, clusters and segments in range
    void check_tree(const Tree& tr) const {
        const int k = tr.parent.size(), C = groups_.size();
        if (k == 0 || static_cast<int>(tr.clusters.size()) != k || static_cast<int>(tr.cn.size()) != k || static_cast<int>(tr.dbl.size()) != k)
            throw std::invalid_argument("clusters, cn and doubling flags need one entry per clone");
        for (int v = 1; v < k; ++v)
            if (tr.parent[v] < 0 || tr.parent[v] >= k)
                throw std::invalid_argument("parent " + std::to_string(tr.parent[v]) + " of clone " + std::to_string(v) + " is out of range");
        for (int v = 1; v < k; ++v) {
            int x = v;
            for (int j = 0; j < k && x != 0; ++j) x = tr.parent[x];
            if (x != 0) throw std::invalid_argument("parent array is not a tree rooted at 0");
        }
        for (int v = 0; v < k; ++v) {
            for (int c : tr.clusters[v])
                if (c < 0 || c >= C) throw std::invalid_argument("cluster " + std::to_string(c) + " of clone " + std::to_string(v) + " is out of range");
            for (auto [s, x, y] : tr.cn[v])
                if (s < 0 || s >= S_)
                    throw std::invalid_argument("segment " + std::to_string(s) + " of an event of clone " + std::to_string(v) + " is out of range");
        }
    }

    void read_trees(const std::vector<TreeArg>& trees, const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& u0,
                    std::vector<Tree>& ts, std::vector<std::vector<std::vector<double>>>& us) const {
        const int T = trees.size();
        if (static_cast<int>(u0.size()) != T) throw std::invalid_argument("one u0 per tree");
        ts.resize(T);
        us.resize(T);
        for (int t = 0; t < T; ++t) {
            auto& [par, cl, cn, db] = trees[t];
            ts[t] = Tree{par, cl, cn, db};
            const int k = par.size();
            check_tree(ts[t]);
            if (u0[t].ndim() != 2 || u0[t].shape(0) != P_ || u0[t].shape(1) != k) throw std::invalid_argument("u0 must be (samples x clones)");
            us[t].assign(P_, std::vector<double>(k));
            for (int p = 0; p < P_; ++p)
                for (int v = 0; v < k; ++v) us[t][p][v] = u0[t].data()[p * k + v];
        }
    }

    // scores every tree on the pool of threads; with out, keeps the final states of the keep best trees
    void run(const std::vector<Tree>& ts, const std::vector<std::vector<std::vector<double>>>& us, int rounds, int max_iterations,
             const std::vector<std::shared_ptr<const TreeState>>& init, const std::vector<std::vector<double>>& kin, int keep,
             bool want_M, std::vector<Result>& res, std::vector<std::shared_ptr<TreeState>>* out) const {
        const int T = ts.size();
        py::gil_scoped_release release;
        std::atomic<int> next{0};
        std::exception_ptr error;
        std::mutex error_mutex, keep_mutex;
        std::vector<std::pair<double, int>> heap;  // max-heap of the kept (loss, tree)
        auto work = [&]() {
            for (int t; (t = next++) < T;) {
                try {
                    const bool want = out && keep > 0 && warm_state_;
                    std::shared_ptr<TreeState> st = want ? std::make_shared<TreeState>() : nullptr;
                    res[t] = score_one(ts[t], us[t], rounds, max_iterations, init.empty() ? nullptr : init[t].get(),
                                       st.get(), kin.empty() || kin[t].empty() ? nullptr : &kin[t], want_M,
                                       T < threads_ ? (threads_ + T - 1) / T : 1);
                    if (want && std::isfinite(res[t].loss) && !st->s.empty()) {
                        std::lock_guard<std::mutex> lock(keep_mutex);
                        const std::pair<double, int> key{res[t].loss, t};
                        if (static_cast<int>(heap.size()) < keep) {
                            heap.push_back(key);
                            std::push_heap(heap.begin(), heap.end());
                            (*out)[t] = std::move(st);
                        } else if (key < heap.front()) {
                            std::pop_heap(heap.begin(), heap.end());
                            (*out)[heap.back().second].reset();
                            heap.back() = key;
                            std::push_heap(heap.begin(), heap.end());
                            (*out)[t] = std::move(st);
                        }
                    }
                } catch (...) {
                    std::lock_guard<std::mutex> lock(error_mutex);
                    if (!error) error = std::current_exception();
                    next = T;
                }
            }
        };
        std::vector<std::thread> pool;
        const int nt = std::min(threads_, T);
        for (int j = 1; j < nt; ++j) pool.emplace_back(work);
        work();
        for (auto& th : pool) th.join();
        if (error) std::rethrow_exception(error);
    }

    void fill_common(const std::vector<Tree>& ts, const std::vector<std::vector<std::vector<double>>>& us, const std::vector<Result>& res,
                     py::array_t<double>& loss, py::array_t<double>& lower, py::list& u) const {
        const int T = ts.size();
        for (int t = 0; t < T; ++t) {
            loss.mutable_data()[t] = res[t].loss;
            lower.mutable_data()[t] = res[t].lower;
            const int k = ts[t].parent.size();
            py::array_t<double> a({P_, k});
            const auto& src = res[t].u.empty() ? us[t] : res[t].u;
            for (int p = 0; p < P_; ++p)
                for (int v = 0; v < k; ++v) a.mutable_data()[p * k + v] = src[p][v];
            u.append(a);
        }
    }

    py::list multiplicities_of(const std::vector<Tree>& ts, const std::vector<Result>& res) const {
        py::list Ms;
        for (size_t t = 0; t < ts.size(); ++t) {
            if (res[t].M.empty()) {
                Ms.append(py::none());
                continue;
            }
            const int k = ts[t].parent.size();
            py::array_t<int> a({n_, k});
            for (int i = 0; i < n_; ++i)
                for (int v = 0; v < k; ++v) a.mutable_data()[i * k + v] = res[t].M[i][v];
            Ms.append(a);
        }
        return Ms;
    }

    struct Group {
        const std::vector<int>* idx;
        int c, s;
        bool event;                         // the edge of c changes s: two SNV birth positions
        std::shared_ptr<const OptTable> T;  // options (O) and their positions and priors (E)
        const std::vector<std::vector<int>>& O() const { return T->O; }
        const std::vector<Entry>& E() const { return T->E; }
        double lost = 0.0;                  // P(lost | before): the all-zeros vector, not an option
        double wb = 0.0, wa = 1.0;          // SNV birth weights (before, after)
        bool three = false;                 // three SNV birth positions (a doubling edge with an event on s)
        double lostm = 0.0, wm = 0.0;       // P(lost | mid), omega_mid (three positions)
        std::vector<int> chosen;            // option of every SNV of the group

        // -log prior of every option: (omega_before P(o | before) + omega_after P(o | after)) / den
        std::vector<double> neg_log_prior() const {
            const auto& E = T->E;
            std::vector<double> out(E.size());
            if (three) {
                const double den = wb * (1.0 - lost) + wm * (1.0 - lostm) + wa;
                for (size_t o = 0; o < E.size(); ++o) out[o] = -std::log((wb * E[o].pb + wm * E[o].pm + wa * E[o].pa) / den);
                return out;
            }
            const double den = wb * (1.0 - lost) + wa;
            for (size_t o = 0; o < E.size(); ++o) out[o] = -std::log((wb * E[o].pb + wa * E[o].pa) / den);
            return out;
        }
    };

    // The option table of an SNV of a group on the edge into w with states st (of one segment): Options::of, from
    // the cache when option_cache is on. The table depends only on the states, doubling flags and shape of the subtree
    // of w, the state of w's parent, whether the edge into w changes the segment, and the number of clones (the key).
    std::shared_ptr<const OptTable> table_of(const std::vector<State>& st, const std::vector<std::vector<int>>& ch,
                                             const std::vector<int>& parent, const std::vector<int>& dbl, int w, bool event) const {
        auto build = [&]() {
            Options opt{st, ch, dbl, cap_};
            auto table = opt.of(parent, w, event);
            auto t = std::make_shared<OptTable>();
            for (auto& [vec, e] : table) {
                t->O.push_back(vec);
                t->E.push_back(e);
            }
            return std::shared_ptr<const OptTable>(std::move(t));
        };
        if (!option_cache_) return build();
        const int k = parent.size(), p = parent[w];
        thread_local std::vector<int> key, stack;
        key.clear();
        key.insert(key.end(), {k, w, p, event ? 1 : 0, st[p].first, st[p].second});
        stack.assign(1, w);
        while (!stack.empty()) {  // preorder, children in the order of ch
            const int y = stack.back();
            stack.pop_back();
            key.insert(key.end(), {y, parent[y], st[y].first, st[y].second, dbl[y] != 0 ? 1 : 0, static_cast<int>(ch[y].size())});
            for (auto it = ch[y].rbegin(); it != ch[y].rend(); ++it) stack.push_back(*it);
        }
        {
            std::lock_guard<std::mutex> lock(oc_mutex_);
            auto it = oc_.find(key);
            if (it != oc_.end()) {
                ++oc_hits_;
                return it->second;
            }
        }
        auto t = build();
        std::lock_guard<std::mutex> lock(oc_mutex_);
        ++oc_misses_;
        if (oc_.size() >= static_cast<size_t>(option_cache_size_)) oc_.clear();
        oc_.emplace(key, t);
        return t;
    }

    // Port of sapling.cn.grow.omega_objective: -sum_i log prior_i - alpha (log x + log(1 - x)).
    static double omega_objective(const std::vector<double>& pb, const std::vector<double>& pa, double lost, double x, double alpha) {
        const double ob = x, oa = 1.0 - x;
        const double den = ob * (1.0 - lost) + oa;
        double f = 0.0;
        for (size_t i = 0; i < pb.size(); ++i) f -= std::log((ob * pb[i] + oa * pa[i]) / den);
        return f - alpha * (std::log(ob) + std::log(oa));
    }

    // Port of sapling.cn.grow.omega_step (minorize-maximize on omega_before, kept only if F did not increase).
    static double omega_step(const std::vector<double>& pb, const std::vector<double>& pa, double lost, double x, double alpha,
                             int steps = 100, double tol = 1e-12) {
        const double n = static_cast<double>(pb.size());
        const double N = n + 2.0 * alpha;
        double y = x;
        for (int t = 0; t < steps; ++t) {
            double rb = 0.0;
            for (size_t i = 0; i < pb.size(); ++i) rb += y * pb[i] / (y * pb[i] + (1.0 - y) * pa[i]);
            const double c = -n * lost / (1.0 - y * lost);
            const double B = rb + alpha;
            const double cn = c + N;
            const double y_next = 2.0 * B / (cn + std::sqrt(cn * cn - 4.0 * c * B));
            const double moved = std::abs(y_next - y);
            y = y_next;
            if (moved <= tol) break;
        }
        return omega_objective(pb, pa, lost, y, alpha) <= omega_objective(pb, pa, lost, x, alpha) ? y : x;
    }

    // Port of sapling.cn.grow.omega_objective3 (three SNV birth positions).
    static double omega_objective3(const std::vector<std::array<double, 3>>& P, double lb, double lm, const std::array<double, 3>& om,
                                   double alpha) {
        const double den = om[0] * (1.0 - lb) + om[1] * (1.0 - lm) + om[2];
        double f = 0.0;
        for (const auto& p : P) f -= std::log((om[0] * p[0] + om[1] * p[1] + om[2] * p[2]) / den);
        return f - alpha * (std::log(om[0]) + std::log(om[1]) + std::log(om[2]));
    }

    // Port of sapling.cn.grow.omega_step3 (minorize-maximize on the three SNV birth weights, kept only if F did not
    // increase).
    static std::array<double, 3> omega_step3(const std::vector<std::array<double, 3>>& P, double lb, double lm,
                                             const std::array<double, 3>& om, double alpha, int steps = 100,
                                             double tol = 1e-12, int bisect = 100) {
        const double n = static_cast<double>(P.size());
        const double g1[3] = {1.0 - lb, 1.0 - lm, 1.0};
        std::array<double, 3> y = om;
        for (int t = 0; t < steps; ++t) {
            double R[3] = {0.0, 0.0, 0.0};
            for (const auto& p : P) {
                const double sm = y[0] * p[0] + y[1] * p[1] + y[2] * p[2];
                for (int j = 0; j < 3; ++j) R[j] += y[j] * p[j] / sm;
            }
            const double den = y[0] * g1[0] + y[1] * g1[1] + y[2] * g1[2];
            double g[3], a[3];
            for (int j = 0; j < 3; ++j) { g[j] = n * g1[j] / den; a[j] = R[j] + alpha; }
            const double A = a[0] + a[1] + a[2];
            const double gmax = std::max(g[0], std::max(g[1], g[2])), gmin = std::min(g[0], std::min(g[1], g[2]));
            double lo = std::max(A - gmax, -gmin), hi = A - gmin;
            for (int b = 0; b < bisect; ++b) {
                const double mid = 0.5 * (lo + hi);
                const double f = a[0] / (mid + g[0]) + a[1] / (mid + g[1]) + a[2] / (mid + g[2]);
                if (f > 1.0) lo = mid; else hi = mid;
            }
            const double lam = 0.5 * (lo + hi);
            double z[3];
            for (int j = 0; j < 3; ++j) z[j] = a[j] / (lam + g[j]);
            const double sz = z[0] + z[1] + z[2];
            std::array<double, 3> nxt{z[0] / sz, z[1] / sz, z[2] / sz};
            double moved = 0.0;
            for (int j = 0; j < 3; ++j) moved = std::max(moved, std::abs(nxt[j] - y[j]));
            y = nxt;
            if (moved <= tol) break;
        }
        return omega_objective3(P, lb, lm, y, alpha) <= omega_objective3(P, lb, lm, om, alpha) ? y : om;
    }

    Result score_one(const Tree& tr, const std::vector<std::vector<double>>& u0, int rounds, int max_iterations,
                     const TreeState* init = nullptr, TreeState* out = nullptr, const std::vector<double>* kappa_in = nullptr,
                     bool want_M = true, int sample_threads = 1) const {
        const int k = tr.parent.size();
        long long t_ = now_ns();
        auto lap = [&](int j) { const long long t2 = now_ns(); tm_[j] += t2 - t_; t_ = t2; };
        // states, in an order where parents come first
        std::vector<std::vector<int>> ch(k);
        for (int v = 1; v < k; ++v) ch[tr.parent[v]].push_back(v);
        std::vector<int> order{0};
        for (size_t j = 0; j < order.size(); ++j)
            for (int c : ch[order[j]]) order.push_back(c);
        std::vector<std::vector<State>> st(S_, std::vector<State>(k, {1, 1}));
        std::vector<std::vector<char>> event(k, std::vector<char>(S_, 0));
        for (int v = 1; v < k; ++v)
            for (auto [s, x, y] : tr.cn[v]) event[v][s] = 1;
        for (size_t j = 1; j < order.size(); ++j) {
            const int v = order[j], p = tr.parent[v];
            if (tr.dbl[v]) {  // a doubling: every segment from (a, b) to (2a, 2b); a change unless (0, 0)
                for (int s = 0; s < S_; ++s) {
                    st[s][v] = {2 * st[s][p].first, 2 * st[s][p].second};
                    if (st[s][v] != st[s][p]) event[v][s] = 1;
                }
                for (auto [s, x, y] : tr.cn[v]) st[s][v] = {x, y};  // an event on a doubling edge acts after it
                continue;
            }
            for (int s = 0; s < S_; ++s) st[s][v] = st[s][p];
            for (auto [s, x, y] : tr.cn[v]) st[s][v] = {x, y};
        }
        // prior "transition": -log P of the states and doublings (independent of u)
        double tp_term = 0.0;
        if (tprior_) {
            std::vector<int> region(k, -1);
            for (size_t j = 1; j < order.size(); ++j) {
                const int v = order[j];
                region[v] = tr.dbl[v] ? v : region[tr.parent[v]];
            }
            for (int s = 0; s < S_; ++s) tp_term += seg_nlp(tr, k, st[s]);
            tp_term += dbl_nlp(tr, region);
        }
        lap(0);
        // multiplicity options of every (cluster, segment)
        std::vector<Group> groups;
        for (int w = 1; w < k; ++w)
            for (int c : tr.clusters[w])
                for (int s = 0; s < S_; ++s) {
                    const auto& idx = groups_[c][s];
                    if (idx.empty()) continue;
                    auto table = table_of(st[s], ch, tr.parent, tr.dbl, w, event[w][s] != 0);
                    if (table->O.empty()) return Result{};  // infinite loss
                    Group g{&idx, c, s, event[w][s] != 0, std::move(table)};
                    if (g.event && is_dev(st[s], tr.parent, tr.dbl, w)) {  // three positions, 1/3 each
                        g.three = true;
                        g.wb = g.wm = g.wa = 1.0 / 3;
                        std::tie(g.lost, g.lostm) = p_lost_dev(st[s], tr.parent, w);
                    } else if (g.event) {
                        g.wb = g.wa = 0.5;  // uniform start
                        const int p = tr.parent[w];
                        for (int h = 0; h < 2; ++h)  // port of sapling.cn.tree.p_lost
                            if (allele(st[s][p], h) >= 1)
                                g.lost += hit(st[s][p], h) * transition(allele(st[s][p], h), allele(st[s][w], h), 1, 0, tr.dbl[w] != 0);
                    }
                    groups.push_back(std::move(g));
                }
        std::vector<int> by_key(groups.size());  // groups in the order of (cluster, segment)
        for (size_t j = 0; j < groups.size(); ++j) by_key[j] = j;
        std::sort(by_key.begin(), by_key.end(), [&](int a, int b) {
            return std::make_pair(groups[a].c, groups[a].s) < std::make_pair(groups[b].c, groups[b].s);
        });
        lap(1);
        // squared error of calls of states that no clone has
        std::vector<double> missing(P_, 0.0);
        for (int s = 0; s < S_ && !gauss_; ++s) {
            std::set<State> present(st[s].begin(), st[s].end());
            for (int p = 0; p < P_; ++p)
                for (auto [x, y, m] : calls_[p][s])
                    if (!present.count({x, y})) missing[p] += weight_[p][s] * m * m;
        }

        lap(2);
        Result r;
        r.u = u0;
        TreeState held;  // the state of the last solve (warm_state)
        std::vector<std::vector<int>> M(n_, std::vector<int>(k, 0)), prev;
        std::vector<double> lp(P_), l1p(P_);
        double prior_term = 0.0;
        for (int round = 0; round < rounds; ++round) {
            for (Group& g : groups) {
                std::vector<double> nlp;
                if (prior_) nlp = g.neg_log_prior();
                g.chosen.assign(g.idx->size(), 0);
                const auto& gO = g.O();
                const int nO = gO.size();
                // per (option, sample), the loss of one variant read (logp) and of one reference read (log1mp):
                // log q and log(1 - q) of the clipped VAF (nu = 0, negated in the sum below), or the read-error
                // loss's -log t and -log(1 - t) continued below nu (nu > 0)
                std::vector<double> logp(nO * P_), log1mp(nO * P_);
                for (int o = 0; o < nO; ++o)
                    for (int p = 0; p < P_; ++p) {
                        double y = 0.0;
                        for (int v = 0; v < k; ++v) y += gO[o][v] * r.u[p][v];
                        if (nu_ > 0.0) {
                            const double q = y / chat_[p][g.s], a = 1.0 - 2.0 * nu_;
                            logp[o * P_ + p] = nlog_ext(t_var(nu_ + a * q), nu_);
                            log1mp[o * P_ + p] = nlog_ext(nu_ + a * (1.0 - q), nu_);
                            continue;
                        }
                        const double q = std::min(std::max(y / chat_[p][g.s], 1e-12), 1.0 - 1e-12);
                        logp[o * P_ + p] = std::log(q);
                        log1mp[o * P_ + p] = std::log1p(-q);
                    }
                const double* gv = gv_[g.c][g.s].data();
                const double* gr = gr_[g.c][g.s].data();
                // beta-binomial (bb_): the VAF of every (option, sample), clipped as above with nu = 0
                std::vector<double> xq;
                if (bb_) {
                    xq.resize(static_cast<size_t>(nO) * P_);
                    for (int o = 0; o < nO; ++o)
                        for (int p = 0; p < P_; ++p) {
                            double y = 0.0;
                            for (int v = 0; v < k; ++v) y += gO[o][v] * r.u[p][v];
                            const double x = y / chat_[p][g.s];
                            xq[o * P_ + p] = nu_ > 0.0 ? x : std::min(std::max(x, 1e-12), 1.0 - 1e-12);
                        }
                }
                for (size_t q = 0; q < g.idx->size(); ++q) {
                    const int i = (*g.idx)[q];
                    const double* vq = gv + q * P_;
                    const double* rq = gr + q * P_;
                    int best = 0;
                    double best_nll = INF;
                    for (int o = 0; o < nO; ++o) {
                        double nll = 0.0;
                        const double* lp_o = logp.data() + o * P_;
                        const double* l1_o = log1mp.data() + o * P_;
                        if (bb_) {
                            for (int p = 0; p < P_; ++p) {
                                if (bbp(p)) nll += bb_row(xq[o * P_ + p], vq[p], vq[p] + rq[p], p);
                                else if (nu_ > 0.0) nll += vq[p] * lp_o[p] + rq[p] * l1_o[p];
                                else nll -= vq[p] * lp_o[p] + rq[p] * l1_o[p];
                            }
                        } else if (nu_ > 0.0)
                            for (int p = 0; p < P_; ++p) nll += vq[p] * lp_o[p] + rq[p] * l1_o[p];
                        else
                            for (int p = 0; p < P_; ++p) nll -= vq[p] * lp_o[p] + rq[p] * l1_o[p];
                        if (prior_) nll = nll + nlp[o];
                        if (nll < best_nll) { best_nll = nll; best = o; }
                    }
                    M[i] = gO[best];
                    g.chosen[q] = best;
                }
            }
            lap(3);
            if (round > 0 && M == prev) break;
            if (prior_) prior_term = update_omega(groups, by_key);
            lap(4);
            // rows of fastppm-CN: one per SNV, or (merge_rows) one per (segment, multiplicities) in the order of
            // first occurrence by SNV index, with the reads summed in SNV index order
            std::vector<std::vector<int>> Mr;
            std::vector<int> segr, row_of;
            std::vector<double> cnt;
            const bool merge = merge_rows_ && !bb_;  // beta-binomial: one row per SNV (a sum of counts is not beta-binomial)
            if (merge) {
                std::unordered_map<std::vector<int>, int, VecHash> key;
                key.reserve(n_);
                row_of.resize(n_);
                std::vector<int> kk(k + 1);
                for (int i = 0; i < n_; ++i) {
                    kk[0] = seg_[i];
                    std::copy(M[i].begin(), M[i].end(), kk.begin() + 1);
                    auto it = key.emplace(kk, static_cast<int>(Mr.size()));
                    if (it.second) {
                        Mr.push_back(M[i]);
                        segr.push_back(seg_[i]);
                        cnt.push_back(0.0);
                    }
                    row_of[i] = it.first->second;
                    cnt[row_of[i]] += 1.0;
                }
            }
            const int nr = merge ? static_cast<int>(Mr.size()) : n_;
            const bool keep_state = warm_state_ && (out != nullptr || round + 1 < rounds);
            // keys of the SNV rows, to match the rows of an earlier state
            std::vector<int> keys;
            const int width = k + 1;
            if (warm_state_) {
                keys.resize(static_cast<size_t>(nr) * width);
                for (int j = 0; j < nr; ++j) {
                    keys[static_cast<size_t>(j) * width] = merge ? segr[j] : j;
                    const auto& m = merge ? Mr[j] : M[j];
                    std::copy(m.begin(), m.end(), keys.begin() + static_cast<size_t>(j) * width + 1);
                }
            }
            const TreeState* from = round == 0 ? init : (warm_state_ ? &held : nullptr);
            TreeState next;
            if (keep_state) next.s.resize(P_);
            double L = 0.0, lb = 0.0;
            std::vector<std::vector<double>> u(P_);
            std::vector<double> kap(P_);
            lap(5);
            // the instance of every sample: the tree, states and rows once, the reads and calls per sample
            CopyNumberADMM::Instance in;
            in.parent = tr.parent;
            if (!gauss_) in.states = st;  // gaussian: no state rows (and no state-fraction term); quad rows per sample
            if (merge) {
                in.multiplicity = std::move(Mr);
                in.segment = std::move(segr);
                if (merge_clip_) in.row_snvs = cnt;
            } else {
                in.multiplicity = M;
                in.segment = seg_;
            }
            if (nu_ > 0.0) in.error_rate = {nu_};  // tangent point tau = nu (Instance::error_threshold empty)
            in.vaf_cap = vcap_;
            struct Out { double loss, lower; long long iterations; };
            std::vector<Out> sol(P_);
            auto solve_sample = [&](int p, CopyNumberADMM::Instance& in) {
                long long t_ = now_ns();
                auto lap = [&](int j) { const long long t2 = now_ns(); tm_[j] += t2 - t_; t_ = t2; };
                if (bb_) in.precision = {prec_[p]};  // +inf (or above kMaxPrecision): that sample's rows stay binomial
                if (merge) {
                    in.variant.assign(nr, 0.0);
                    in.total.assign(nr, 0.0);
                    for (int i = 0; i < n_; ++i) {
                        in.variant[row_of[i]] += V_[p][i];
                        in.total[row_of[i]] += D_[p][i];
                    }
                } else {
                    in.variant = V_[p];
                    in.total = D_[p];
                }
                in.mean_copy_number = chat_[p];
                if (gauss_) {
                    // L_s = sum_p 1/2 |W_sp r_sp|^2: two quad rows per segment, row j with m_j(v) = W[j, 0] a(v, s) +
                    // W[j, 1] b(v, s), target W[j] . (hat c^a_sp, hat c^b_sp), weight 1/2
                    in.quad_rows.resize(2 * S_);
                    for (int s = 0; s < S_; ++s)
                        for (int j = 0; j < 2; ++j) {
                            auto& q = in.quad_rows[2 * s + j];
                            const double w0 = W_[p][s][2 * j], w1 = W_[p][s][2 * j + 1];
                            q.m.resize(k);
                            for (int v = 0; v < k; ++v) q.m[v] = w0 * st[s][v].first + w1 * st[s][v].second;
                            q.target = w0 * ca_[p][s] + w1 * cb_[p][s];
                            q.weight = 0.5;
                        }
                } else {
                    in.state_fractions = calls_[p];
                    in.segment_weight = weight_[p];
                }
                CopyNumberADMM::Options opt;
                opt.kappa = kappa_in && std::isfinite((*kappa_in)[p]) && (*kappa_in)[p] > 0.0 ? (*kappa_in)[p] : kappa_;
                opt.eps = eps_;
                opt.max_iterations = max_iterations;
                opt.initial_usages = r.u[p];
                if (warm_state_ && from && static_cast<int>(from->s.size()) == P_ && from->s[p].width == width)
                    opt.initial_state = match_state(from->s[p], keys, nr, width);
                opt.return_state = keep_state;
                lap(6);
                auto res = CopyNumberADMM::solve(in, opt);
                lap(7);
                tm_[10] += static_cast<long long>(res.setup_ms * 1e6);
                sol[p] = {res.loss + missing[p], res.lower_bound + missing[p], static_cast<long long>(res.iterations)};
                u[p] = std::move(res.usages);
                kap[p] = res.kappa;
                if (keep_state) {
                    SampleState& ss = next.s[p];
                    ss.width = width;
                    ss.keys = keys;
                    ss.snv_rows = nr;
                    ss.w = std::move(res.state);
                }
                lap(8);
            };
            // the samples are independent given the multiplicities: with threads to spare (fewer trees than threads,
            // run) they are solved in parallel, each thread on its own copy of the instance; the same results
            if (sample_threads > 1) {
                std::atomic<int> next_p{0};
                pool_for(std::min(sample_threads, P_), sample_threads, [&](int) {
                    CopyNumberADMM::Instance mine = in;
                    for (int p; (p = next_p++) < P_;) solve_sample(p, mine);
                });
            } else {
                for (int p = 0; p < P_; ++p) solve_sample(p, in);
            }
            for (const Out& x : sol) {
                L += x.loss;
                lb += x.lower;
                r.iterations += x.iterations;
                r.solves += 1;
            }
            t_ = now_ns();
            if (keep_state) held = std::move(next);
            r.loss = L + prior_term + tp_term;
            r.lower = lb + prior_term + tp_term;
            r.u = std::move(u);
            r.kappa = std::move(kap);
            prev = M;
        }
        lap(9);
        if (want_M) r.M = std::move(prev);  // n x k per tree: only when asked (a batch of HG008 trees would not fit)
        if (out && warm_state_) *out = std::move(held);
        return r;
    }

    // The warm state of a solve whose SNV rows have these keys, from an earlier state: the frequencies, the
    // multipliers and y-update starts of the SNV rows with the same key (NaN for the others), and the multipliers
    // of the state rows (the same rows, for the same tree).
    static CopyNumberADMM::WarmState match_state(const SampleState& a, const std::vector<int>& keys, int nr, int width) {
        CopyNumberADMM::WarmState w;
        w.frequencies = a.w.frequencies;
        const int na = a.snv_rows;
        const int state_rows = static_cast<int>(a.w.multipliers.size()) - na;
        w.multipliers.assign(nr + std::max(state_rows, 0), std::numeric_limits<double>::quiet_NaN());
        w.prox.assign(nr, std::numeric_limits<double>::quiet_NaN());
        std::map<std::vector<int>, int> pos;
        for (int j = 0; j < na; ++j)
            pos.emplace(std::vector<int>(a.keys.begin() + static_cast<size_t>(j) * width, a.keys.begin() + static_cast<size_t>(j + 1) * width), j);
        std::vector<int> kk(width);
        for (int j = 0; j < nr; ++j) {
            std::copy(keys.begin() + static_cast<size_t>(j) * width, keys.begin() + static_cast<size_t>(j + 1) * width, kk.begin());
            auto it = pos.find(kk);
            if (it == pos.end()) continue;
            w.multipliers[j] = a.w.multipliers[it->second];
            if (it->second < static_cast<int>(a.w.prox.size())) w.prox[j] = a.w.prox[it->second];
        }
        for (int r = 0; r < state_rows; ++r) w.multipliers[nr + r] = a.w.multipliers[na + r];
        return w;
    }

    // Port of sapling.cn.grow._update_omega and _prior_term: an omega_step of the SNV birth weights
    // of every group with a change on its edge, then -sum_i log prior(M_i) (SNVs in index order)
    // - alpha sum log omega (groups in the order of (cluster, segment)).
    double update_omega(std::vector<Group>& groups, const std::vector<int>& by_key) const {
        std::vector<double> nlp(n_, 0.0);
        for (Group& g : groups) {
            if (g.three) {
                std::vector<std::array<double, 3>> P;
                for (int o : g.chosen) P.push_back({g.E()[o].pb, g.E()[o].pm, g.E()[o].pa});
                const auto y = omega_step3(P, g.lost, g.lostm, {g.wb, g.wm, g.wa}, alpha_);
                g.wb = y[0];
                g.wm = y[1];
                g.wa = y[2];
            } else if (g.event) {
                std::vector<double> pb, pa;
                for (int o : g.chosen) {
                    pb.push_back(g.E()[o].pb);
                    pa.push_back(g.E()[o].pa);
                }
                const double x = omega_step(pb, pa, g.lost, g.wb, alpha_);
                g.wb = x;
                g.wa = 1.0 - x;
            }
            const auto lp = g.neg_log_prior();
            for (size_t q = 0; q < g.chosen.size(); ++q) nlp[(*g.idx)[q]] = lp[g.chosen[q]];
        }
        double tot = 0.0;
        for (double x : nlp) tot += x;
        for (int j : by_key)
            if (groups[j].three) tot -= alpha_ * (std::log(groups[j].wb) + std::log(groups[j].wm) + std::log(groups[j].wa));
            else if (groups[j].event) tot -= alpha_ * (std::log(groups[j].wb) + std::log(groups[j].wa));
        return tot;
    }

    // ------------------------------------------------------------ segment step: helpers

    void read_one(const TreeArg& tree, const py::array_t<double, py::array::c_style | py::array::forcecast>& u, Tree& tr,
                  std::vector<std::vector<double>>& uu) const {
        std::vector<Tree> ts;
        std::vector<std::vector<std::vector<double>>> us;
        read_trees({tree}, {u}, ts, us);
        tr = std::move(ts[0]);
        uu = std::move(us[0]);
    }

    template <class F>
    void parallel_for(int N, F f) const {
        py::gil_scoped_release release;
        pool_for(N, threads_, f);
    }

    // f(0), ..., f(N - 1) on up to `threads` threads (the caller's included), without the GIL
    template <class F>
    static void pool_for(int N, int threads, F f) {
        std::atomic<int> next{0};
        std::exception_ptr error;
        std::mutex error_mutex;
        auto work = [&]() {
            for (int j; (j = next++) < N;) {
                try {
                    f(j);
                } catch (...) {
                    std::lock_guard<std::mutex> lock(error_mutex);
                    if (!error) error = std::current_exception();
                    next = N;
                }
            }
        };
        std::vector<std::thread> pool;
        const int nt = std::min(threads, N);
        for (int j = 1; j < nt; ++j) pool.emplace_back(work);
        work();
        for (auto& th : pool) th.join();
        if (error) std::rethrow_exception(error);
    }

    // the parts of a tree that every segment shares
    struct SegTree {
        int k;
        std::vector<std::vector<int>> ch;
        std::vector<int> order;    // parents first
        std::vector<int> region;   // the doubling clone at or above v (v included), -1: none
    };

    SegTree seg_tree(const Tree& tr) const {
        SegTree c;
        c.k = tr.parent.size();
        c.ch.assign(c.k, {});
        for (int v = 1; v < c.k; ++v) c.ch[tr.parent[v]].push_back(v);
        c.order = {0};
        for (size_t j = 0; j < c.order.size(); ++j)
            for (int x : c.ch[c.order[j]]) c.order.push_back(x);
        if (static_cast<int>(c.order.size()) != c.k) throw std::invalid_argument("parent array is not a tree rooted at 0");
        c.region.assign(c.k, -1);
        for (size_t j = 1; j < c.order.size(); ++j) {
            const int v = c.order[j];
            c.region[v] = tr.dbl[v] ? v : c.region[tr.parent[v]];
        }
        return c;
    }

    // the states of every segment and whether each edge changes it
    void all_states(const Tree& tr, const SegTree& c, std::vector<std::vector<State>>& st, std::vector<std::vector<char>>& change) const {
        st.assign(S_, {});
        change.assign(S_, {});
        std::vector<std::vector<State>> ev(S_, std::vector<State>(c.k, {-1, -1}));
        for (int v = 0; v < c.k; ++v)
            for (auto [s, x, y] : tr.cn[v]) ev.at(s)[v] = {x, y};
        for (int s = 0; s < S_; ++s) seg_states(tr, c, ev[s], st[s], change[s]);
    }

    // the copy-number events of segment s: ev[v], the state set by the edge into v, or (-1, -1)
    std::vector<State> seg_config(const Tree& tr, int s) const {
        std::vector<State> ev(tr.parent.size(), {-1, -1});
        for (size_t v = 0; v < tr.parent.size(); ++v)
            for (auto [s2, x, y] : tr.cn[v])
                if (s2 == s) ev[v] = {x, y};
        return ev;
    }

    // states on s of every clone, and whether the edge into each clone changes s (as in score_one)
    void seg_states(const Tree& tr, const SegTree& c, const std::vector<State>& ev, std::vector<State>& st,
                    std::vector<char>& change) const {
        st.assign(c.k, {1, 1});
        change.assign(c.k, 0);
        for (size_t j = 1; j < c.order.size(); ++j) {
            const int v = c.order[j], p = tr.parent[v];
            if (tr.dbl[v] && ev[v].first >= 0) {  // an event on a doubling edge acts after the doubling
                st[v] = ev[v];
                change[v] = 1;
            } else if (tr.dbl[v]) {
                st[v] = {2 * st[p].first, 2 * st[p].second};
                change[v] = st[v] != st[p];
            } else if (ev[v].first >= 0) {
                st[v] = ev[v];
                change[v] = 1;
            } else {
                st[v] = st[p];
            }
        }
    }

    // the validity rules on one segment (Tree.valid and Search._ok restricted to s); with recurrence_ the same state
    // may be set by several events of s (anywhere), else each (s, B) at most once per region
    bool seg_valid(const Tree& tr, const SegTree& c, const std::vector<State>& ev, const std::vector<State>& st) const {
        std::set<std::pair<State, int>> seen;
        for (int v = 1; v < c.k; ++v) {
            if (ev[v].first < 0) continue;
            if (tr.dbl[v] && !doubling_events_) return false;
            const State& ap = st[tr.parent[v]];
            const State a = tr.dbl[v] ? State{2 * ap.first, 2 * ap.second} : ap;  // the state the event acts on
            if ((a.first == 0 && ev[v].first > 0) || (a.second == 0 && ev[v].second > 0)) return false;
            if (a == ev[v]) return false;
            if (!recurrence_ && !seen.insert({ev[v], c.region[v]}).second) return false;
        }
        return true;
    }

    // L_s of the events ev of segment s at fixed u (see segment_losses); +inf if a group has no option
    // memo (one segment, one tree with the clusters fixed, one u): the losses of its SNV groups. The loss of the group
    // of clone w depends on the events of s only through the states of w's parent and of w's subtree and change[w].
    struct GroupMemo {
        std::vector<std::vector<int>> sub;  // the subtree of every clone
        std::unordered_map<std::vector<int>, double, VecHash> loss;
        std::vector<int> key;
        explicit GroupMemo(const SegTree& c) : sub(c.k) {
            for (int j = c.k - 1; j >= 0; --j) {  // children first
                const int v = c.order[j];
                sub[v].push_back(v);
                for (int w : c.ch[v]) sub[v].insert(sub[v].end(), sub[w].begin(), sub[w].end());
            }
        }
    };

    double seg_loss(const Tree& tr, const SegTree& c, int s, const std::vector<State>& ev, const std::vector<std::vector<double>>& u,
                    int rounds, const std::vector<std::vector<int>>* Mg = nullptr,
                    const Omega* om = nullptr, GroupMemo* memo = nullptr) const {
        const int k = c.k;
        std::vector<State> st;
        std::vector<char> change;
        seg_states(tr, c, ev, st, change);
        double L = frac_loss(s, st, u);
        if (tprior_) L += seg_nlp(tr, k, st);  // prior "transition": -log P_s
        // SNV groups (c, s)
        for (int w = 1; w < k; ++w)
            for (int cl : tr.clusters[w]) {
                if (groups_[cl][s].empty()) continue;
                if (memo) {
                    auto& key = memo->key;
                    key.assign({cl, change[w], st[tr.parent[w]].first, st[tr.parent[w]].second});
                    for (int v : memo->sub[w]) {
                        key.push_back(st[v].first);
                        key.push_back(st[v].second);
                    }
                    auto it = memo->loss.find(key);
                    if (it == memo->loss.end()) it = memo->loss.emplace(key, group_loss(tr, c, st, change, w, cl, s, u, rounds)).first;
                    L += it->second;
                } else {
                    L += group_loss(tr, c, st, change, w, cl, s, u, rounds, Mg, om);
                }
                if (!std::isfinite(L)) return INF;
            }
        return L;
    }

    // the state-fraction term of L_s at fixed u: (f_B - mu_B)^2 for the states of the tree, mu_B^2 for called states
    // no clone has (st: the state on s of every clone)
    double frac_loss(int s, const std::vector<State>& st, const std::vector<std::vector<double>>& u) const {
        const int k = st.size();
        double L = 0.0;
        if (gauss_) {  // cn_loss "gaussian": sum_p 1/2 r_sp^T V_sp^-1 r_sp = 1/2 |W_sp r_sp|^2
            for (int p = 0; p < P_; ++p) {
                double A = 0.0, B = 0.0;
                for (int v = 0; v < k; ++v) {
                    A += u[p][v] * st[v].first;
                    B += u[p][v] * st[v].second;
                }
                const auto& W = W_[p][s];
                const double ra = ca_[p][s] - A, rb = cb_[p][s] - B;
                const double z0 = W[0] * ra + W[1] * rb, z1 = W[2] * ra + W[3] * rb;
                L += 0.5 * (z0 * z0 + z1 * z1);
            }
            return L;
        }
        std::map<State, double> present;
        for (const State& b : st) present[b] = 0.0;
        for (int p = 0; p < P_; ++p) {
            for (auto& [b, f] : present) f = 0.0;
            for (int v = 0; v < k; ++v) present[st[v]] += u[p][v];
            std::map<State, double> mu;
            for (auto [x, y, m] : calls_[p][s]) mu[{x, y}] += m;
            for (auto& [b, f] : present) {
                auto it = mu.find(b);
                const double d = f - (it == mu.end() ? 0.0 : it->second);
                L += weight_[p][s] * d * d;
            }
            for (auto [x, y, m] : calls_[p][s])
                if (!present.count({x, y})) L += weight_[p][s] * m * m;
        }
        return L;
    }

    // The loss of the SNVs of cluster cl on segment s, introduced on the edge into w, at fixed u: their row losses
    // (fastppm-CN's loss: the binomial loss of the unclipped VAF, +inf outside [0, 1], or the read-error loss) and
    // (prior "copy") -sum log prior(M_i) - alpha log omega of the group. The multiplicities and omega are those of
    // a score's alternation at u (choose with omega, omega_step; from the uniform start, up to `rounds` times or
    // until no choice changes), or given (Mg, om). st, change: the states of s and whether each edge changes s.
    // +inf if the group has no option.
    double group_loss(const Tree& tr, const SegTree& c, const std::vector<State>& st, const std::vector<char>& change, int w,
                      int cl, int s, const std::vector<std::vector<double>>& u, int rounds,
                      const std::vector<std::vector<int>>* Mg = nullptr,
                      const Omega* om = nullptr) const {
        const int k = c.k;
        const auto& idx = groups_[cl][s];
        const auto tab = table_of(st, c.ch, tr.parent, tr.dbl, w, change[w] != 0);
        if (tab->O.empty()) return INF;
        const auto& O = tab->O;
        const auto& E = tab->E;
        const bool event = change[w] != 0;
        const bool three = event && is_dev(st, tr.parent, tr.dbl, w);
        double lost = 0.0, wb = 0.0, wa = 1.0, lostm = 0.0, wm = 0.0;
        if (three) {
            wb = wm = wa = 1.0 / 3;
            std::tie(lost, lostm) = p_lost_dev(st, tr.parent, w);
        } else if (event) {
            wb = wa = 0.5;
            const int p = tr.parent[w];
            for (int h = 0; h < 2; ++h)
                if (allele(st[p], h) >= 1)
                    lost += hit(st[p], h) * transition(allele(st[p], h), allele(st[w], h), 1, 0, tr.dbl[w] != 0);
        }
        auto nlp_of = [&]() {
            std::vector<double> out(E.size());
            if (three) {
                const double den = wb * (1.0 - lost) + wm * (1.0 - lostm) + wa;
                for (size_t o = 0; o < E.size(); ++o) out[o] = -std::log((wb * E[o].pb + wm * E[o].pm + wa * E[o].pa) / den);
                return out;
            }
            const double den = wb * (1.0 - lost) + wa;
            for (size_t o = 0; o < E.size(); ++o) out[o] = -std::log((wb * E[o].pb + wa * E[o].pa) / den);
            return out;
        };
        const int nO = O.size(), m = idx.size();
        std::vector<double> q(static_cast<size_t>(nO) * P_), A(q.size()), B(q.size());
        for (int o = 0; o < nO; ++o)
            for (int p = 0; p < P_; ++p) {
                double y = 0.0;
                for (int v = 0; v < k; ++v) y += O[o][v] * u[p][v];
                const double x = y / chat_[p][s];
                q[o * P_ + p] = x;
                if (nu_ > 0.0) {
                    const double a = 1.0 - 2.0 * nu_;
                    A[o * P_ + p] = nlog_ext(t_var(nu_ + a * x), nu_);
                    B[o * P_ + p] = nlog_ext(nu_ + a * (1.0 - x), nu_);
                } else {
                    const double xc = std::min(std::max(x, 1e-12), 1.0 - 1e-12);
                    A[o * P_ + p] = -std::log(xc);
                    B[o * P_ + p] = -std::log1p(-xc);
                }
            }
        // the row loss as the choice uses it (without the prior), SNVs x options
        std::vector<double> nll(static_cast<size_t>(m) * nO);
        for (int j = 0; j < m; ++j) {
            const int i = idx[j];
            for (int o = 0; o < nO; ++o) {
                double x = 0.0;
                if (bb_) {  // beta-binomial in the samples with a finite precision (the VAF clipped as A, B with nu = 0)
                    for (int p = 0; p < P_; ++p) {
                        if (bbp(p)) {
                            const double xo = q[o * P_ + p];
                            x += bb_row(nu_ > 0.0 ? xo : std::min(std::max(xo, 1e-12), 1.0 - 1e-12), V_[p][i], D_[p][i], p);
                        } else {
                            x += V_[p][i] * A[o * P_ + p] + (D_[p][i] - V_[p][i]) * B[o * P_ + p];
                        }
                    }
                } else {
                    for (int p = 0; p < P_; ++p) x += V_[p][i] * A[o * P_ + p] + (D_[p][i] - V_[p][i]) * B[o * P_ + p];
                }
                nll[static_cast<size_t>(j) * nO + o] = x;
            }
        }
        std::vector<int> chosen(m, 0);
        if (Mg) {
            std::map<std::vector<int>, int> pos;
            for (int o = 0; o < nO; ++o) pos[O[o]] = o;
            for (int j = 0; j < m; ++j) {
                auto it = pos.find((*Mg)[idx[j]]);
                if (it == pos.end()) throw std::invalid_argument("M: multiplicities of SNV " + std::to_string(idx[j]) + " are not an option");
                chosen[j] = it->second;
            }
            if (prior_ && event) {
                auto it = om->find({cl, s});
                if (it == om->end()) throw std::invalid_argument("omega: missing group (" + std::to_string(cl) + ", " + std::to_string(s) + ")");
                if (three) {
                    if (it->second.size() != 3) throw std::invalid_argument("omega: a group with three SNV birth positions needs (before, mid, after)");
                    wb = it->second[0];
                    wm = it->second[1];
                    wa = it->second[2];
                } else {
                    wb = it->second.at(0);
                    wa = 1.0 - it->second.at(0);
                }
            }
        } else {
            std::vector<int> prev;
            for (int round = 0; round < rounds; ++round) {
                std::vector<double> nlp;
                if (prior_) nlp = nlp_of();
                for (int j = 0; j < m; ++j) {
                    int best = 0;
                    double bv = INF;
                    for (int o = 0; o < nO; ++o) {
                        double x = nll[static_cast<size_t>(j) * nO + o];
                        if (prior_) x = x + nlp[o];
                        if (x < bv) { bv = x; best = o; }
                    }
                    chosen[j] = best;
                }
                if (round > 0 && chosen == prev) break;
                if (prior_ && three) {
                    std::vector<std::array<double, 3>> P;
                    for (int o : chosen) P.push_back({E[o].pb, E[o].pm, E[o].pa});
                    const auto y = omega_step3(P, lost, lostm, {wb, wm, wa}, alpha_);
                    wb = y[0];
                    wm = y[1];
                    wa = y[2];
                } else if (prior_ && event) {
                    std::vector<double> pb, pa;
                    for (int o : chosen) {
                        pb.push_back(E[o].pb);
                        pa.push_back(E[o].pa);
                    }
                    wb = omega_step(pb, pa, lost, wb, alpha_);
                    wa = 1.0 - wb;
                }
                prev = chosen;
            }
        }
        double L = 0.0;
        std::vector<double> nlp;
        if (prior_) nlp = nlp_of();
        for (int j = 0; j < m; ++j) {
            const int o = chosen[j], i = idx[j];
            if (nu_ > 0.0) {
                L += nll[static_cast<size_t>(j) * nO + o];
            } else {
                for (int p = 0; p < P_; ++p) {
                    const double x = q[o * P_ + p], v = V_[p][i], d = D_[p][i];
                    if (x < 0.0 || x > 1.0) return INF;
                    if (bbp(p)) L += bb_row(x, v, d, p);
                    else L += (v == 0.0 ? 0.0 : -v * std::log(x)) + (d - v == 0.0 ? 0.0 : -(d - v) * std::log(1.0 - x));
                }
            }
            if (prior_) L += nlp[o];
        }
        if (prior_ && three) L -= alpha_ * (std::log(wb) + std::log(wm) + std::log(wa));
        else if (prior_ && event) L -= alpha_ * (std::log(wb) + std::log(wa));
        return L;
    }

    // L_c: the loss of the SNVs of cluster cl at fixed u when cl lies on the edge into w (the sum of its groups (cl, s)),
    // the states of every segment from the tree's events (st[s], change[s]); +inf if a group has no option
    double cluster_loss(const Tree& tr, const SegTree& c, const std::vector<std::vector<State>>& st,
                        const std::vector<std::vector<char>>& change, int cl, int w, const std::vector<std::vector<double>>& u,
                        int rounds, const std::vector<std::vector<int>>* Mg = nullptr,
                        const Omega* om = nullptr) const {
        double L = 0.0;
        for (int s = 0; s < S_; ++s) {
            if (groups_[cl][s].empty()) continue;
            L += group_loss(tr, c, st[s], change[s], w, cl, s, u, rounds, Mg, om);
            if (!std::isfinite(L)) return INF;
        }
        return L;
    }

    struct SegResult {
        double base = INF, best = INF;
        int moves = 0;
        std::vector<State> ev;
    };

    // the segment step on one segment (see segment_pass)
    SegResult seg_search(const Tree& tr, const SegTree& c, int s, const std::vector<std::vector<double>>& u,
                         const std::vector<std::pair<int, int>>& adds, int rounds, int max_moves) const {
        SegResult r;
        r.ev = seg_config(tr, s);
        std::vector<int> others(c.k);  // events of the clone that stay whatever happens on s
        for (int v = 0; v < c.k; ++v)
            others[v] = static_cast<int>(tr.clusters[v].size()) + static_cast<int>(tr.cn[v].size()) - (r.ev[v].first >= 0 ? 1 : 0) +
                        (tr.dbl[v] ? 1 : 0);
        r.base = r.best = seg_loss(tr, c, s, r.ev, u, rounds);
        std::vector<State> st, best_ev;
        std::vector<char> change;
        for (; r.moves < max_moves; ++r.moves) {
            double best = r.best;
            const double tol = 1e-12 * std::max(1.0, std::abs(r.best));
            bool found = false;
            auto consider = [&](const std::vector<State>& cand) {
                seg_states(tr, c, cand, st, change);
                if (!seg_valid(tr, c, cand, st)) return;
                const double L = seg_loss(tr, c, s, cand, u, rounds);
                if (L < best - tol) {
                    best = L;
                    best_ev = cand;
                    found = true;
                }
            };
            std::vector<State> cand = r.ev;
            for (int v = 1; v < c.k; ++v) {
                if (r.ev[v].first < 0) continue;
                const State b = r.ev[v];
                if (others[v] > 0) {
                    cand[v] = {-1, -1};
                    consider(cand);                                   // drop
                    for (int w = 1; w < c.k; ++w) {                   // move to another clone
                        if (w == v || (tr.dbl[w] && !doubling_events_) || r.ev[w].first >= 0) continue;
                        cand[w] = b;
                        consider(cand);
                        cand[w] = {-1, -1};
                    }
                }
                for (auto [x, y] : adds) {                            // change its state
                    if (State{x, y} == b) continue;
                    cand[v] = {x, y};
                    consider(cand);
                }
                cand[v] = b;
            }
            for (auto [x, y] : adds)                                  // add a state
                for (int w = 1; w < c.k; ++w) {
                    if ((tr.dbl[w] && !doubling_events_) || r.ev[w].first >= 0) continue;
                    cand[w] = {x, y};
                    consider(cand);
                    cand[w] = {-1, -1};
                }
            if (!found) break;
            r.ev = best_ev;
            r.best = best;
        }
        return r;
    }

    // ------------------------------------------------------------ segment step under a budget of events

    struct BudgetSeg {
        double base = INF, neutral = INF;        // L_s of the tree, after the count-neutral moves
        int moves = 0;                           // count-neutral moves applied
        std::vector<State> ev;                   // the events of s after the count-neutral moves
        std::vector<double> add_L, rm_L;         // L_s after each step of the add / removal sequence
        std::vector<std::vector<State>> add_ev, rm_ev;
        std::vector<int> add_kind, rm_kind;      // add: 0 new state, 1 parallel; removal: 0 drop, 1 merge
        long screened = 0, evaluated = 0;        // parallel adds pre-screened by the state-fraction term / evaluated fully
    };

    // the states "on s": those set by the events of s (ev), or (wide) the states of the clones on s (st), which adds
    // (1, 1) and states reached by a doubling
    static std::set<State> on_segment(const std::vector<State>& ev, const std::vector<State>& st, bool wide) {
        std::set<State> b;
        if (wide) b.insert(st.begin(), st.end());
        else
            for (const State& x : ev)
                if (x.first >= 0) b.insert(x);
        return b;
    }

    // the states the moves of s may set: add_states[s] and the states on s (sorted)
    static std::vector<State> move_states(const std::vector<std::pair<int, int>>& adds, const std::set<State>& on) {
        std::set<State> b(on);
        for (auto [x, y] : adds) b.insert({x, y});
        return {b.begin(), b.end()};
    }

    // The segment step on one segment under a budget (see segment_budget_pass).
    BudgetSeg seg_budget(const Tree& tr, const SegTree& c, int s, const std::vector<std::vector<double>>& u,
                         const std::vector<std::pair<int, int>>& adds, int rounds, int max_moves, int m, bool allow_empty,
                         int add_seq, int rm_seq, bool wide) const {
        BudgetSeg r;
        const int k = c.k;
        r.ev = seg_config(tr, s);
        std::vector<int> others(k);  // events of the clone that stay whatever happens on s
        for (int v = 0; v < k; ++v)
            others[v] = static_cast<int>(tr.clusters[v].size()) + static_cast<int>(tr.cn[v].size()) - (r.ev[v].first >= 0 ? 1 : 0) +
                        (tr.dbl[v] ? 1 : 0);
        auto removable = [&](int v) { return allow_empty || others[v] > 0; };
        std::vector<int> depth(k, 0);
        for (size_t j = 1; j < c.order.size(); ++j) depth[c.order[j]] = depth[tr.parent[c.order[j]]] + 1;
        auto lca = [&](int a, int b) {
            while (depth[a] > depth[b]) a = tr.parent[a];
            while (depth[b] > depth[a]) b = tr.parent[b];
            while (a != b) { a = tr.parent[a]; b = tr.parent[b]; }
            return a;
        };
        std::vector<State> st;
        std::vector<char> change;
        auto valid = [&](const std::vector<State>& cand) {  // and every allele within the prior's range (30 copies)
            seg_states(tr, c, cand, st, change);
            for (const State& x : st)
                if (x.first > 30 || x.second > 30) return false;
            return seg_valid(tr, c, cand, st);
        };
        r.base = r.neutral = seg_loss(tr, c, s, r.ev, u, rounds);
        // count-neutral moves (move one event to a clone without an event on s, change the state of one), best first
        for (; r.moves < max_moves; ++r.moves) {
            seg_states(tr, c, r.ev, st, change);
            const std::vector<State> B = move_states(adds, on_segment(r.ev, st, wide));
            double best = r.neutral;
            const double tol = 1e-12 * std::max(1.0, std::abs(r.neutral));
            std::vector<State> cand = r.ev, best_ev;
            bool found = false;
            auto consider = [&]() {
                if (!valid(cand)) return;
                const double L = seg_loss(tr, c, s, cand, u, rounds);
                if (L < best - tol) { best = L; best_ev = cand; found = true; }
            };
            for (int v = 1; v < k; ++v) {
                if (r.ev[v].first < 0) continue;
                const State b = r.ev[v];
                if (removable(v)) {
                    cand[v] = {-1, -1};
                    for (int w = 1; w < k; ++w) {
                        if (w == v || (tr.dbl[w] && !doubling_events_) || r.ev[w].first >= 0) continue;
                        cand[w] = b;
                        consider();
                        cand[w] = {-1, -1};
                    }
                }
                for (const State& x : B) {
                    if (x == b) continue;
                    cand[v] = x;
                    consider();
                }
                cand[v] = b;
            }
            if (!found) break;
            r.ev = best_ev;
            r.neutral = best;
        }
        // the add sequence: the best add (a state not on s, every clone; a state on s, the best m by the state-fraction
        // term), applied, then the next
        std::vector<State> cur = r.ev;
        double Lc = r.neutral;
        for (int step = 0; step < add_seq; ++step) {
            seg_states(tr, c, cur, st, change);
            const std::set<State> present = on_segment(cur, st, wide);
            const std::vector<State> B = move_states(adds, present);
            double best = INF;
            int kind = -1;
            std::vector<State> cand = cur, best_ev;
            struct Par { double f; int w; State b; };
            std::vector<Par> par;
            for (const State& b : B)
                for (int w = 1; w < k; ++w) {
                    if ((tr.dbl[w] && !doubling_events_) || cur[w].first >= 0) continue;
                    cand[w] = b;
                    if (valid(cand)) {
                        if (present.count(b)) {
                            par.push_back({frac_loss(s, st, u) + (tprior_ ? seg_nlp(tr, k, st) : 0.0), w, b});
                        } else {
                            const double L = seg_loss(tr, c, s, cand, u, rounds);
                            if (L < best) { best = L; best_ev = cand; kind = 0; }
                        }
                    }
                    cand[w] = {-1, -1};
                }
            r.screened += par.size();
            std::stable_sort(par.begin(), par.end(), [](const Par& a, const Par& b) { return a.f < b.f; });
            for (int j = 0; j < std::min<int>(m, par.size()); ++j) {
                cand[par[j].w] = par[j].b;
                const double L = seg_loss(tr, c, s, cand, u, rounds);
                ++r.evaluated;
                if (L < best) { best = L; best_ev = cand; kind = 1; }
                cand[par[j].w] = {-1, -1};
            }
            if (kind < 0 || !std::isfinite(best)) break;
            cur = best_ev;
            Lc = best;
            r.add_L.push_back(best);
            r.add_ev.push_back(best_ev);
            r.add_kind.push_back(kind);
        }
        // the removal sequence: the least increase of L_s over dropping one event and merging two events of one state
        // into one at their lowest common ancestor, applied, then the next
        cur = r.ev;
        Lc = r.neutral;
        for (int step = 0; step < rm_seq; ++step) {
            double best = INF;
            int kind = -1;
            std::vector<State> cand = cur, best_ev;
            auto consider = [&](int kd) {
                if (!valid(cand)) return;
                const double L = seg_loss(tr, c, s, cand, u, rounds);
                if (L < best) { best = L; best_ev = cand; kind = kd; }
            };
            for (int v = 1; v < k; ++v) {
                if (cur[v].first < 0 || !removable(v)) continue;
                cand[v] = {-1, -1};
                consider(0);
                cand[v] = cur[v];
            }
            for (int v1 = 1; v1 < k; ++v1) {
                if (cur[v1].first < 0 || !removable(v1)) continue;
                for (int v2 = v1 + 1; v2 < k; ++v2) {
                    if (cur[v2] != cur[v1] || !removable(v2)) continue;
                    const int w = lca(v1, v2);
                    if (w == 0 || w == v1 || w == v2 || (tr.dbl[w] && !doubling_events_) || cur[w].first >= 0) continue;
                    cand[v1] = cand[v2] = {-1, -1};
                    cand[w] = cur[v1];
                    consider(1);
                    cand[v1] = cand[v2] = cur[v1];
                    cand[w] = {-1, -1};
                }
            }
            if (kind < 0 || !std::isfinite(best)) break;
            cur = best_ev;
            Lc = best;
            r.rm_L.push_back(best);
            r.rm_ev.push_back(best_ev);
            r.rm_kind.push_back(kind);
        }
        (void)Lc;
        return r;
    }

    // The segment step on one segment under the transition prior (see segment_tm_pass): the moves of seg_budget's
    // count-neutral moves, add sequence and removal sequence, all in one best-move loop by L_s.
    SegResult seg_tm(const Tree& tr, const SegTree& c, int s, const std::vector<std::vector<double>>& u,
                     const std::vector<std::pair<int, int>>& adds, int rounds, int max_moves, int m, bool wide) const {
        SegResult r;
        const int k = c.k;
        r.ev = seg_config(tr, s);
        std::vector<int> others(k);  // events of the clone that stay whatever happens on s
        for (int v = 0; v < k; ++v)
            others[v] = static_cast<int>(tr.clusters[v].size()) + static_cast<int>(tr.cn[v].size()) - (r.ev[v].first >= 0 ? 1 : 0) +
                        (tr.dbl[v] ? 1 : 0);
        std::vector<int> depth(k, 0);
        for (size_t j = 1; j < c.order.size(); ++j) depth[c.order[j]] = depth[tr.parent[c.order[j]]] + 1;
        auto lca = [&](int a, int b) {
            while (depth[a] > depth[b]) a = tr.parent[a];
            while (depth[b] > depth[a]) b = tr.parent[b];
            while (a != b) { a = tr.parent[a]; b = tr.parent[b]; }
            return a;
        };
        std::vector<State> st;
        std::vector<char> change;
        auto valid = [&](const std::vector<State>& cand) {  // and every copy number within the cap (30 copies)
            seg_states(tr, c, cand, st, change);
            for (const State& x : st)
                if (x.first > 30 || x.second > 30) return false;
            return seg_valid(tr, c, cand, st);
        };
        const State none{-1, -1};
        GroupMemo memo(c);
        r.base = r.best = seg_loss(tr, c, s, r.ev, u, rounds, nullptr, nullptr, &memo);
        for (; r.moves < max_moves; ++r.moves) {
            const std::vector<State> cur = r.ev;
            seg_states(tr, c, cur, st, change);
            const std::set<State> present = on_segment(cur, st, wide);
            const std::vector<State> B = move_states(adds, present);
            double best = r.best;
            const double tol = 1e-12 * std::max(1.0, std::abs(r.best));
            std::vector<State> cand = cur, best_ev;
            bool found = false;
            auto consider = [&]() {
                if (!valid(cand)) return;
                const double L = seg_loss(tr, c, s, cand, u, rounds, nullptr, nullptr, &memo);
                if (L < best - tol) { best = L; best_ev = cand; found = true; }
            };
            for (int v = 1; v < k; ++v) {  // drop, move, change of state
                if (cur[v].first < 0) continue;
                const State b = cur[v];
                if (others[v] > 0) {
                    cand[v] = none;
                    consider();
                    for (int w = 1; w < k; ++w) {
                        if (w == v || (tr.dbl[w] && !doubling_events_) || cur[w].first >= 0) continue;
                        cand[w] = b;
                        consider();
                        cand[w] = none;
                    }
                }
                for (const State& x : B) {
                    if (x == b) continue;
                    cand[v] = x;
                    consider();
                }
                cand[v] = b;
            }
            for (int v1 = 1; v1 < k; ++v1) {  // merge two events of one state at their lowest common ancestor
                if (cur[v1].first < 0 || others[v1] <= 0) continue;
                for (int v2 = v1 + 1; v2 < k; ++v2) {
                    if (cur[v2] != cur[v1] || others[v2] <= 0) continue;
                    const int w = lca(v1, v2);
                    if (w == 0 || w == v1 || w == v2 || (tr.dbl[w] && !doubling_events_) || cur[w].first >= 0) continue;
                    cand[v1] = cand[v2] = none;
                    cand[w] = cur[v1];
                    consider();
                    cand[v1] = cand[v2] = cur[v1];
                    cand[w] = none;
                }
            }
            // add: a state not on s on every clone (all computed); a state on s (pre-screened, the best m computed)
            struct Par { double f; int w; State b; };
            std::vector<Par> par;
            for (const State& b : B)
                for (int w = 1; w < k; ++w) {
                    if ((tr.dbl[w] && !doubling_events_) || cur[w].first >= 0) continue;
                    cand[w] = b;
                    if (valid(cand)) {
                        if (present.count(b))
                            par.push_back({frac_loss(s, st, u) + (tprior_ ? seg_nlp(tr, k, st) : 0.0), w, b});
                        else
                            consider();
                    }
                    cand[w] = none;
                }
            std::stable_sort(par.begin(), par.end(), [](const Par& a, const Par& b) { return a.f < b.f; });
            for (int j = 0; j < std::min<int>(m, par.size()); ++j) {
                cand[par[j].w] = par[j].b;
                consider();
                cand[par[j].w] = none;
            }
            if (!found) break;
            r.ev = best_ev;
            r.best = best;
        }
        return r;
    }
};

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "Sapling-CN scoring core: the loss of many clone trees at once";
    py::class_<TreeState, std::shared_ptr<TreeState>>(m, "State", "ADMM state of the last solves of a tree (opaque)");
    py::class_<Scorer>(m, "Scorer")
        .def(py::init<py::array_t<int, py::array::c_style | py::array::forcecast>, py::array_t<double, py::array::c_style | py::array::forcecast>,
                      py::array_t<double, py::array::c_style | py::array::forcecast>, py::array_t<int, py::array::c_style | py::array::forcecast>,
                      std::vector<std::vector<std::vector<Call>>>, std::vector<std::vector<double>>, std::vector<std::vector<double>>,
                      double, double, int, int, const std::string&, double, bool, bool, bool, double, const std::string&,
                      py::object, bool>(),
             py::arg("segment"), py::arg("variant"), py::arg("total"), py::arg("cluster"), py::arg("calls"),
             py::arg("mean_copy_number"), py::arg("segment_weight"), py::arg("kappa") = -1.0, py::arg("eps") = 1.0,
             py::arg("threads") = 8, py::arg("cap") = 256, py::arg("prior") = "copy", py::arg("alpha") = 1.0,
             py::arg("merge_rows") = false, py::arg("warm_state") = false, py::arg("merge_clip") = true,
             py::arg("error_rate") = 0.0, py::arg("cn_loss") = "fractions", py::arg("copy_numbers") = py::none(),
             py::arg("vaf_cap") = true,
             "merge_rows: one fastppm-CN row per (segment, chosen multiplicities), reads summed. warm_state: every solve\n"
             "after a tree's first starts from the ADMM state of its previous solve (and score_ex keeps states).\n"
             "merge_clip: with merge_rows, the warm start clips each row's VAF at the resolution of one SNV's reads.\n"
             "error_rate: nu in [0, 1/2), the read-error rate of every SNV row (0: the binomial loss); the multiplicity\n"
             "choice and the solves use the same row loss.\n"
             "vaf_cap (True): hold the variant-read term above t = 1 - nu (the VAF clipped at 1 in that term), in the choice\n"
             "and the solves (fastppm-CN Instance::vaf_cap); no effect with error_rate 0.\n"
             "cn_loss: 'fractions' (the squared error on the state fractions, the calls) or 'gaussian': sum over (s, p) of\n"
             "1/2 r_sp^T V_sp^-1 r_sp, r_sp the observed minus the predicted mean copy numbers (a, b) of s in p; then\n"
             "copy_numbers is (samples x segments x 5) of (chat_a, chat_b, var_a, var_b, cov_ab), the VAF denominator of\n"
             "the SNVs of s is chat_a + chat_b (mean_copy_number is ignored) and the calls are not used by the loss.")
        .def("set_chat", &Scorer::set_chat, py::arg("chat"),
             "set the VAF denominators hat c_sp (samples x segments, positive) of every SNV row; L_s keeps the observed pair")
        .def("set_precision", &Scorer::set_precision, py::arg("precision"),
             "the beta-binomial precision zeta_p of the SNV rows: None (+inf, the binomial or read-error loss), a number or\n"
             "one per sample (> 0; +inf or above 1e100: binomial in that sample). Finite: every SNV row loss is fastppm-CN's\n"
             "beta-binomial row loss (Instance::precision), and merge_rows is off (one row per SNV).")
        .def("precision", &Scorer::get_precision, "the precisions in use (None: +inf everywhere)")
        .def("chat", &Scorer::get_chat, "the VAF denominators hat c_sp in use (samples x segments)")
        .def("set_option_cache", &Scorer::set_option_cache, "option tables cached by key (on by default; size: entries at which it is cleared)",
             py::arg("on"), py::arg("size") = 200000)
        .def("option_cache_stats", &Scorer::option_cache_stats)
        .def("timers", &Scorer::timers, "profile timers of score_one (seconds summed over threads; reset with reset=True)",
             py::arg("reset") = false)
        .def("score", &Scorer::score, py::arg("trees"), py::arg("u0"), py::arg("rounds") = 3, py::arg("max_iterations") = 100000, py::arg("multiplicities") = false,
             "Returns (loss, lower bound, usages) of every tree: two arrays and a list of (samples x clones) arrays.\n"
             "With max_iterations, a solve may stop before its gap reaches eps; its loss is still that of feasible usages.\n"
             "With multiplicities, also a list of (SNVs x clones) arrays: the multiplicities the final usages were fitted to\n"
             "(None for a tree with infinite loss).")
        .def("score_ex", &Scorer::score_ex, py::arg("trees"), py::arg("u0"), py::arg("rounds") = 3, py::arg("max_iterations") = 100000,
             py::arg("states") = py::none(), py::arg("kappa") = py::none(), py::arg("keep_states") = 0, py::arg("multiplicities") = false,
             "score with ADMM states and kappa: returns dict(loss, lower, u, kappa (trees x samples, of the last solves),\n"
             "iterations and solves (per tree: ADMM iterations and solves of fastppm-CN),\n"
             "states (per tree: a State, kept for the keep_states trees of lowest loss with warm_state, else None)[, M]).\n"
             "states: per tree None or a State of an earlier score_ex of the same tree, the start of its first solves.\n"
             "kappa: per tree None or one value per sample (NaN or <= 0: predicted), instead of the prediction.")
        .def("segment_losses", &Scorer::segment_losses, py::arg("tree"), py::arg("u"), py::arg("rounds") = 3,
             py::arg("M") = py::none(), py::arg("omega") = py::none(),
             "The segment loss L_s of every segment at fixed usages u (samples x clones); their sum is the tree's loss at u.\n"
             "Without M, the multiplicities and SNV birth weights are fitted at u (up to `rounds` choices); with M\n"
             "(SNVs x clones) and omega ({(c, s): omega_before}), L_s is evaluated at them.")
        .def("cluster_losses", &Scorer::cluster_losses, py::arg("tree"), py::arg("u"), py::arg("rounds") = 3,
             py::arg("M") = py::none(), py::arg("omega") = py::none(),
             "The cluster loss L_c (rows and prior of the SNVs of c) of every cluster at fixed u (0 off the tree); M, omega\n"
             "as in segment_losses.")
        .def("cluster_pass", &Scorer::cluster_pass, py::arg("tree"), py::arg("u"), py::arg("rounds") = 3,
             "One pass of the cluster step at fixed u: per cluster on the tree (in parallel), its best other clone by L_c.\n"
             "Returns [(c, clone, L_c, best L_c, best clone or -1), ...].")
        .def("prescreen_extensions", &Scorer::prescreen_extensions, py::arg("tree"), py::arg("u"), py::arg("items"),
             py::arg("shares"), py::arg("expand_share"), py::arg("rounds") = 3,
             "L_s of the growth extensions whose new clone carries a lone copy-number event (items: (s, x, y, from clone\n"
             "or -1, required region clone, -1 or -2 for any)), at the usages of expand and/or the shares of the new clone\n"
             "in its parent's usage. Returns [(item, kind 0 leaf / 1 split, p, v, least L_s, its share (-1: expand)), ...].")
        .def("prescreen_cluster_extensions", &Scorer::prescreen_cluster_extensions, py::arg("tree"), py::arg("u"),
             py::arg("clusters"), py::arg("shares"), py::arg("expand_share"), py::arg("rounds") = 3,
             "L_c of the growth extensions whose new clone carries cluster c (moved from its clone), at the usages of\n"
             "expand and/or the shares of the new clone in its parent's usage. Returns [(c, kind 0 leaf / 1 split, p, v,\n"
             "least L_c, its share (-1: expand)), ...].")
        .def("segment_loss_batch", &Scorer::segment_loss_batch, py::arg("trees"), py::arg("u"), py::arg("segs"),
             py::arg("rounds") = 3,
             "L_s of every (tree, u, s) at fixed u (multiplicities and omega fitted at u), in parallel over the items.")
        .def("segment_pass", &Scorer::segment_pass, py::arg("tree"), py::arg("u"), py::arg("add_states"), py::arg("rounds") = 3,
             py::arg("max_moves") = 1000,
             "One pass of the segment step at fixed u: per segment (in parallel), the best move of its copy-number events\n"
             "(move, drop, change of state, add one of add_states[s]) while it lowers L_s, at most max_moves times.\n"
             "Returns [(s, L_s before, L_s after, moves, [(clone, x, y), ...]), ...] for every segment.")
        .def("set_recurrence", &Scorer::set_recurrence, py::arg("on"),
             "on: a copy-number state may be set by several events of one segment (validity of the segment moves)")
        .def("recurrence", &Scorer::recurrence)
        .def("set_doubling_events", &Scorer::set_doubling_events, py::arg("on"),
             "on: copy-number events may lie on a doubling edge, after the doubling (validity and placement of the\n"
             "segment and budget moves)")
        .def("doubling_events", &Scorer::doubling_events)
        .def("segment_budget_pass", &Scorer::segment_budget_pass, py::arg("tree"), py::arg("u"), py::arg("add_states"),
             py::arg("rounds") = 3, py::arg("max_moves") = 1000, py::arg("m") = 3, py::arg("allow_empty") = false,
             py::arg("add_seq") = 3, py::arg("rm_seq") = 3, py::arg("wide_states") = false,
             "One pass of the segment step under a budget at fixed u (per segment, in parallel): count-neutral moves to\n"
             "convergence, then a greedy add sequence and a greedy removal sequence (drops, merges) from there.\n"
             "Returns [(s, L_s, L_s neutral, moves, events, [(L_s, kind, events)] adds, [(L_s, kind, events)] removals,\n"
             "parallel adds screened, parallel adds computed), ...]. The states on s: those set by its events, or\n"
             "(wide_states) every clone's state on s ((1, 1) and doubled states included).")
        .def("frac_losses", &Scorer::frac_losses, py::arg("tree"), py::arg("u"),
             "The copy-number term of L_s of every segment at fixed u (state fractions, or the Gaussian with cn_loss gaussian).")
        .def("cn_loss", [](const Scorer& s) { return s.cn_loss_name(); })
        .def("set_transition", &Scorer::set_transition, py::arg("on"), py::arg("gamma_plus"), py::arg("gamma_minus"),
             py::arg("xi"), py::arg("gamma_d"),
             "The transition prior (decifer2 docs/methods/transition-matrix.md): with on, every score adds -log P of the\n"
             "states and doublings, and every segment loss L_s (segment_losses, the passes, the pre-screens) adds -log P_s.\n"
             "The parameters are kept when off (log_prior uses them).")
        .def("transition", &Scorer::transition_params, "(on, gamma_plus, gamma_minus, xi, gamma_d)")
        .def("log_prior", &Scorer::log_prior, py::arg("tree"),
             "log P of a tree: (log P_s of every segment, the doubling term); log P is their sum.")
        .def("segment_tm_pass", &Scorer::segment_tm_pass, py::arg("tree"), py::arg("u"), py::arg("add_states"),
             py::arg("rounds") = 3, py::arg("max_moves") = 1000, py::arg("m") = 3, py::arg("wide_states") = false,
             "One pass of the segment step under the transition prior at fixed u (per segment, in parallel): the best of\n"
             "move, change of state, add (new state: all computed; a state on s: the best m of the pre-screen), drop and\n"
             "merge at the lowest common ancestor, while it lowers L_s. Returns [(s, L_s before, L_s after, moves,\n"
             "[(clone, x, y), ...]), ...].")
        .def("segment_tm_gains", &Scorer::segment_tm_gains, py::arg("trees"), py::arg("u"), py::arg("add_states"),
             py::arg("rounds") = 3, py::arg("max_moves") = 1000, py::arg("m") = 3, py::arg("wide_states") = false,
             "Per tree, the summed gain of segment_tm_pass at its usages, in parallel over the (tree, segment) pairs.");
}
