// Exact bottleneck distance between persistence diagrams — no CGAL.
// (GUDHI's Gudhi::persistence_diagram::bottleneck_distance depends on CGAL's
// Kd_tree, which is GPL-3; this replaces it for the permissive build.)
//
// Algorithm: split essential (infinite-death) points — they must match each
// other by birth (sorted), infinite distance on count mismatch. For the
// finite part, binary-search the answer over the candidate set (all pairwise
// L-infinity costs and all half-persistences); feasibility of a threshold r
// is a perfect-matching test on the standard bipartite reduction
// (P1 + diagonal slots) x (P2 + diagonal slots) via Hopcroft-Karp.
// Complexity O(n^2.5 log n) — diagrams in this library are small.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace tdageom {

namespace detail_bottleneck {

using Diagram = std::vector<std::pair<double, double>>;

inline double linf(const std::pair<double, double>& a,
                   const std::pair<double, double>& b) {
  return std::max(std::fabs(a.first - b.first),
                  std::fabs(a.second - b.second));
}

inline double diag_cost(const std::pair<double, double>& p) {
  return (p.second - p.first) / 2.0;
}

// Hopcroft-Karp maximum bipartite matching on adjacency lists.
class HopcroftKarp {
 public:
  HopcroftKarp(std::size_t left, std::size_t right)
      : n_left_(left), adj_(left), match_l_(left, kFree), match_r_(right, kFree) {}

  void add_edge(std::size_t l, std::size_t r) { adj_[l].push_back(int(r)); }

  std::size_t max_matching() {
    std::size_t result = 0;
    while (bfs()) {
      for (std::size_t l = 0; l < n_left_; ++l) {
        if (match_l_[l] == kFree && dfs(int(l))) ++result;
      }
    }
    return result;
  }

 private:
  static constexpr int kFree = -1;

  bool bfs() {
    std::queue<int> q;
    dist_.assign(n_left_, -1);
    for (std::size_t l = 0; l < n_left_; ++l) {
      if (match_l_[l] == kFree) {
        dist_[l] = 0;
        q.push(int(l));
      }
    }
    bool found = false;
    while (!q.empty()) {
      const int l = q.front();
      q.pop();
      for (const int r : adj_[std::size_t(l)]) {
        const int l2 = match_r_[std::size_t(r)];
        if (l2 == kFree) {
          found = true;
        } else if (dist_[std::size_t(l2)] < 0) {
          dist_[std::size_t(l2)] = dist_[std::size_t(l)] + 1;
          q.push(l2);
        }
      }
    }
    return found;
  }

  bool dfs(int l) {
    for (const int r : adj_[std::size_t(l)]) {
      const int l2 = match_r_[std::size_t(r)];
      if (l2 == kFree ||
          (dist_[std::size_t(l2)] == dist_[std::size_t(l)] + 1 && dfs(l2))) {
        match_l_[std::size_t(l)] = r;
        match_r_[std::size_t(r)] = l;
        return true;
      }
    }
    dist_[std::size_t(l)] = -1;
    return false;
  }

  std::size_t n_left_;
  std::vector<std::vector<int>> adj_;
  std::vector<int> match_l_, match_r_;
  std::vector<int> dist_;
};

// Perfect matching exists on (P1 + n2 diagonal slots) x (P2 + n1 slots)
// with edges of cost <= r?
inline bool feasible(const Diagram& d1, const Diagram& d2, double r) {
  const std::size_t n1 = d1.size(), n2 = d2.size();
  const std::size_t total = n1 + n2;
  HopcroftKarp hk(total, total);
  for (std::size_t i = 0; i < n1; ++i) {
    for (std::size_t j = 0; j < n2; ++j) {
      if (linf(d1[i], d2[j]) <= r) hk.add_edge(i, j);
    }
    if (diag_cost(d1[i]) <= r) {
      for (std::size_t s = 0; s < n1; ++s) hk.add_edge(i, n2 + s);
    }
  }
  for (std::size_t s = 0; s < n2; ++s) {
    for (std::size_t j = 0; j < n2; ++j) {
      if (diag_cost(d2[j]) <= r) hk.add_edge(n1 + s, j);
    }
    for (std::size_t t = 0; t < n1; ++t) hk.add_edge(n1 + s, n2 + t);
  }
  return hk.max_matching() == total;
}

}  // namespace detail_bottleneck

// Exact bottleneck distance. Deaths of +infinity (essential features) match
// among themselves by birth; mismatched essential counts give +infinity.
inline double bottleneck_distance(
    const std::vector<std::pair<double, double>>& diagram1,
    const std::vector<std::pair<double, double>>& diagram2) {
  using detail_bottleneck::diag_cost;
  using detail_bottleneck::linf;

  detail_bottleneck::Diagram fin1, fin2;
  std::vector<double> ess1, ess2;
  for (const auto& p : diagram1) {
    if (std::isinf(p.second)) {
      ess1.push_back(p.first);
    } else {
      fin1.push_back(p);
    }
  }
  for (const auto& p : diagram2) {
    if (std::isinf(p.second)) {
      ess2.push_back(p.first);
    } else {
      fin2.push_back(p);
    }
  }

  double result = 0;
  if (ess1.size() != ess2.size()) {
    return std::numeric_limits<double>::infinity();
  }
  std::sort(ess1.begin(), ess1.end());
  std::sort(ess2.begin(), ess2.end());
  for (std::size_t i = 0; i < ess1.size(); ++i) {
    result = std::max(result, std::fabs(ess1[i] - ess2[i]));
  }

  if (fin1.empty() && fin2.empty()) return result;

  // Candidate values: every pairwise cost and every half-persistence.
  std::vector<double> candidates = {0.0};
  for (const auto& p : fin1) candidates.push_back(diag_cost(p));
  for (const auto& p : fin2) candidates.push_back(diag_cost(p));
  for (const auto& p : fin1) {
    for (const auto& q : fin2) candidates.push_back(linf(p, q));
  }
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()),
                   candidates.end());

  std::size_t lo = 0, hi = candidates.size() - 1;
  // The largest candidate (send everything to its best option) is always
  // feasible, so binary search converges to the smallest feasible candidate.
  while (lo < hi) {
    const std::size_t mid = lo + (hi - lo) / 2;
    if (detail_bottleneck::feasible(fin1, fin2, candidates[mid])) {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  return std::max(result, candidates[lo]);
}

}  // namespace tdageom
