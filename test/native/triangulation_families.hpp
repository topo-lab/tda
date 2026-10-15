// Input families for the 3D triangulation differentials: the native test
// (test_triangulation_geogram.cpp, small size) and the full-scale fuzz and
// timings (benchmarks/triangulation). Sites are flat [x, y, z, w]. The
// generators are seeded and use only integer arithmetic and IEEE doubles,
// so they give the same inputs on every platform.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace tri_families {

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ull) {}
  double next() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return double(s >> 11) / double(1ull << 53);
  }
  int below(int n) { return int(next() * n) % n; }
};

inline std::uint64_t fnv1a(const std::string& s) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  for (const unsigned char ch : s) {
    h ^= ch;
    h *= 0x100000001b3ull;
  }
  return h;
}

inline std::vector<double> uniform(Rng& rng, int n, double wmax) {
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double x = rng.next(), y = rng.next(), z = rng.next(), w = wmax * rng.next();
    c.insert(c.end(), {x, y, z, w});
  }
  return c;
}

// The k x k x k integer grid; sites with x + y + z odd get weight `weight_odd`.
inline std::vector<double> grid(int k, double weight_odd) {
  std::vector<double> c;
  for (int x = 0; x < k; ++x)
    for (int y = 0; y < k; ++y)
      for (int z = 0; z < k; ++z) c.insert(c.end(), {double(x), double(y), double(z), (x + y + z) % 2 ? weight_odd : 0.0});
  return c;
}

inline std::vector<double> fcc(int k) {
  std::vector<double> c;
  for (int x = 0; x < k; ++x)
    for (int y = 0; y < k; ++y)
      for (int z = 0; z < k; ++z)
        if ((x + y + z) % 2 == 0) c.insert(c.end(), {double(x), double(y), double(z), 0.0});
  return c;
}

inline std::vector<double> bcc(int k) {
  std::vector<double> c = grid(k, 0.0);
  for (int x = 0; x + 1 < k; ++x)
    for (int y = 0; y + 1 < k; ++y)
      for (int z = 0; z + 1 < k; ++z) c.insert(c.end(), {x + 0.5, y + 0.5, z + 0.5, 0.0});
  return c;
}

// Points on the unit sphere (rounded): ties only up to rounding.
inline std::vector<double> fibonacci_sphere(int m) {
  std::vector<double> c;
  for (int i = 0; i < m; ++i) {
    const double z = 1 - 2 * (i + 0.5) / m, r = std::sqrt(1 - z * z), phi = 2.399963229728653 * i;
    c.insert(c.end(), {r * std::cos(phi), r * std::sin(phi), z, 0.0});
  }
  return c;
}

// `n` distinct sites of the side^3 integer lattice in random order, each
// coordinate moved by up to jitter/2, weights 0 or from {0, 1/4, 1/2, 3/4},
// then `repeats` copies of random sites appended.
inline std::vector<double> lattice_subset(Rng& rng, int side, int n, bool weighted, double jitter, int repeats) {
  const int cells = side * side * side;
  std::vector<int> idx(static_cast<std::size_t>(cells));
  for (int i = 0; i < cells; ++i) idx[std::size_t(i)] = i;
  for (int i = cells - 1; i > 0; --i) std::swap(idx[std::size_t(i)], idx[std::size_t(rng.below(i + 1))]);
  std::vector<double> c;
  for (int k = 0; k < std::min(n, cells); ++k) {
    const int q = idx[std::size_t(k)];
    double p[3] = {double(q % side), double((q / side) % side), double(q / (side * side))};
    for (double& x : p) x += jitter * (rng.next() - 0.5);
    c.insert(c.end(), {p[0], p[1], p[2], weighted ? 0.25 * rng.below(4) : 0.0});
  }
  const std::size_t base = c.size() / 4;
  for (int r = 0; r < repeats; ++r) {
    const std::size_t i = std::size_t(rng.below(int(base)));
    c.insert(c.end(), {c[4 * i], c[4 * i + 1], c[4 * i + 2], c[4 * i + 3]});
  }
  return c;
}

// The order-2 sites of the k-fold level sweep for m uniform points: pair
// centroids with weight |loc|^2 - mean |a|^2 <= 0 (EO'20 Algorithm 1).
inline std::vector<double> order2_sites(Rng& rng, int m) {
  const auto base = uniform(rng, m, 0);
  std::vector<double> out;
  for (int a = 0; a < m; ++a)
    for (int b = a + 1; b < m; ++b) {
      double loc[3], sq = 0, lsq = 0;
      for (int d = 0; d < 3; ++d) {
        loc[d] = (base[std::size_t(4 * a + d)] + base[std::size_t(4 * b + d)]) / 2;
        sq += base[std::size_t(4 * a + d)] * base[std::size_t(4 * a + d)] +
              base[std::size_t(4 * b + d)] * base[std::size_t(4 * b + d)];
      }
      for (int d = 0; d < 3; ++d) lsq += loc[d] * loc[d];
      out.insert(out.end(), {loc[0], loc[1], loc[2], lsq - sq / 2});
    }
  return out;
}

// Eight points for the k-fold predicate tests (test_kfold_predicates_geogram
// and the recorded fixture rust/tda-core/tests/fixtures/triangulation):
// kind 0 uniform in the unit cube, kind 1 on the 4^3 integer lattice (exact
// ties), kind 2 on the unit sphere up to rounding (a rational
// parametrization, inverse stereographic projection, so no libm function
// decides a bit). Then five distinct indices into them.
struct KfoldRng {
  std::uint64_t s;
  std::uint64_t bits() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
  }
  double next() { return double(bits() >> 11) / double(1ull << 53); }
};

inline std::vector<double> kfold_points(KfoldRng& rng, int kind) {
  std::vector<double> p;
  for (int i = 0; i < 8; ++i) {
    if (kind == 0) {
      const double x = rng.next(), y = rng.next(), z = rng.next();
      p.insert(p.end(), {x, y, z});
    } else if (kind == 1) {
      const double x = double(rng.bits() % 4), y = double(rng.bits() % 4), z = double(rng.bits() % 4);
      p.insert(p.end(), {x, y, z});
    } else {
      const double u = 4 * rng.next() - 2, v = 4 * rng.next() - 2;
      const double s = u * u + v * v + 1;
      p.insert(p.end(), {2 * u / s, 2 * v / s, (u * u + v * v - 1) / s});
    }
  }
  return p;
}

inline std::array<int, 5> kfold_indices(KfoldRng& rng) {
  std::array<int, 5> q{int(rng.bits() % 8), 0, 0, 0, 0};
  for (int k = 1; k < 5; ++k) q[std::size_t(k)] = int((q[std::size_t(k - 1)] + 1 + rng.bits() % 2) % 8);
  return q;
}

// Runs every family: `check(coords, det, merge)` with det = Morton priority
// (the k-fold and Delaunay–Čech paths) or not (the weighted alpha path), and
// merge = repeated sites merged (Delaunay–Čech). `per` sets the size: 9 per
// inputs in all (per = 20,000 is the 180,000-input run of report 01).
// Returns the number of inputs; calls `begin(name, det)` before and
// `report(name, det, inputs)` after each family when given.
template <class Check, class Report, class Begin>
int run_families(int per, Check check, Report report, Begin begin) {
  int total = 0;
  const auto family = [&](const char* name, int count, bool det, bool merge, auto gen) {
    begin(name, det);
    Rng rng(0x9e3779b97f4a7c15ull ^ fnv1a(name) ^ (det ? 1u : 2u));
    for (int i = 0; i < count; ++i) check(gen(rng), det, merge);
    total += count;
    report(name, det, count);
  };
  for (bool det : {true, false}) {
    family("lattice 4^3 subsets, unweighted", per, det, det,
           [](Rng& r) { return lattice_subset(r, 4, 4 + r.below(61), false, 0, 0); });
    family("lattice 4^3 subsets, weights {0,1/4,1/2,3/4}", per, det, det,
           [](Rng& r) { return lattice_subset(r, 4, 4 + r.below(61), true, 0, 0); });
    family("lattice 7^3 subsets (<= 300), unweighted", per / 4, det, det,
           [](Rng& r) { return lattice_subset(r, 7, 50 + r.below(250), false, 0, 0); });
    family("lattice 7^3 subsets (<= 300), weighted", per / 4, det, det,
           [](Rng& r) { return lattice_subset(r, 7, 50 + r.below(250), true, 0, 0); });
    family("lattice 5^3 + 1e-13 jitter", per / 2, det, det,
           [](Rng& r) { return lattice_subset(r, 5, 20 + r.below(106), false, 1e-13, 0); });
    family("uniform n <= 400, weights in [0, 0.02]", per / 2, det, det, [](Rng& r) {
      const int n = 4 + r.below(397);  // drawn first: argument order is unspecified
      const double wmax = 0.02 * r.next();
      return uniform(r, n, wmax);
    });
    family("order-2 sites of 8..20 points (weights <= 0)", per / 4, det, false,
           [](Rng& r) { return order2_sites(r, 8 + r.below(13)); });
  }
  family("lattice 4^3 subsets + repeats (merged)", per, true, true, [](Rng& r) {
    const int n = 4 + r.below(40);
    const int repeats = 1 + r.below(20);
    return lattice_subset(r, 4, n, false, 0, repeats);
  });
  family("uniform + repeats (merged)", per / 2, true, true, [](Rng& r) {
    auto c = uniform(r, 10 + r.below(200), 0);
    const std::size_t n = c.size() / 4;
    for (int k = 0; k < 30; ++k) {
      const std::size_t i = std::size_t(r.below(int(n)));
      c.insert(c.end(), {c[4 * i], c[4 * i + 1], c[4 * i + 2], 0.0});
    }
    return c;
  });
  return total;
}

template <class Check, class Report>
int run_families(int per, Check check, Report report) {
  return run_families(per, check, report, [](const char*, bool) {});
}

template <class Check>
int run_families(int per, Check check) {
  return run_families(per, check, [](const char*, bool, int) {});
}

}  // namespace tri_families
