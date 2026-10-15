// Records rust/tda-core/tests/fixtures/alpha_dcech/cpp_oracle.tsv: the C++
// weighted alpha and Delaunay–Čech builders that the module ran until
// 2026-10-15 (test/native/alpha_complex.hpp and delaunay_cech.hpp, with the
// C++ power sphere and Čech value rule, the C++ reducer
// test/native/twist_persistence.hpp), on a seeded corpus, so that the Rust
// port stays pinned to them after the C++ leaves the repository
// (rust/tda-core/tests/alpha_dcech_fixtures.rs regenerates the same inputs
// and requires the same digests).
//
//   benchmarks/alpha_dcech/run.sh record      # writes the fixture
//
// The generators use integer arithmetic and + - * /, floor and ldexp on
// doubles only (no pow, sin or cos, whose last bits are libm's), and no
// call or expression draws twice from the generator (C++ leaves the order of
// such draws unspecified), so every platform makes the same inputs; each line carries the input's digest, so a
// generator that drifts is told apart from an output that changed. NaN is
// hashed as one bit pattern (its sign is the host's).
//
// Line: <family> <case> <kind> <input digest> ok <filtration digest>
//       <Z/2 diagram digest> <Z/3 diagram digest or ->
//   or: <family> <case> <kind> <input digest> err <status> <message>
// (status 1: std::invalid_argument or std::domain_error; 2: anything else).
#include "../../test/native/alpha_complex.hpp"
#include "../../test/native/delaunay_cech.hpp"
#include "../../test/native/twist_persistence.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  double operator()() {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return double((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
  }
  std::size_t below(std::size_t n) { return std::size_t((*this)() * double(n)) % n; }
};

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void byte(unsigned char b) { h = (h ^ b) * 0x100000001b3ull; }
  void u64(std::uint64_t v) {
    for (int k = 0; k < 8; ++k) byte(static_cast<unsigned char>(v >> (8 * k)));
  }
  void f64(double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, 8);
    if (std::isnan(x)) u = 0x7ff8000000000000ull;
    u64(u);
  }
};

const double kInf = std::numeric_limits<double>::infinity();

// ---- generators (mirrored in rust/tda-core/tests/alpha_dcech_fixtures.rs) ----

std::vector<double> uniform(Rng& u, std::size_t n, int dim, double s, double off) {
  std::vector<double> p(n * std::size_t(dim));
  for (auto& x : p) x = off + s * u();
  return p;
}

std::vector<double> lattice(Rng& u, std::size_t side, int dim, std::size_t n, double step) {
  std::size_t cells = 1;
  for (int d = 0; d < dim; ++d) cells *= side;
  std::vector<std::size_t> id(cells);
  for (std::size_t i = 0; i < cells; ++i) id[i] = i;
  for (std::size_t i = cells; i > 1; --i) {
    const std::size_t j = u.below(i);
    std::swap(id[i - 1], id[j]);
  }
  if (n > cells) n = cells;
  std::vector<double> p;
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t q = id[k];
    for (int d = 0; d < dim; ++d) {
      p.push_back(step * double(q % side));
      q /= side;
    }
  }
  return p;
}

std::vector<double> plane(Rng& u, std::size_t n, bool grid) {
  const double o[3] = {0.3, -0.2, 0.5}, a[3] = {0.6, 0.48, 0}, b[3] = {-0.36, 0.48, 0.8};
  std::size_t side = 1;
  while (side * side < n) ++side;
  std::vector<double> p;
  for (std::size_t i = 0; i < n; ++i) {
    double s, t;
    if (grid) {
      s = double(i % side);
      t = double(i / side);
    } else {
      s = u();
      t = u();
    }
    for (int d = 0; d < 3; ++d) p.push_back(o[d] + s * a[d] + t * b[d]);
  }
  return p;
}

std::vector<double> line(Rng& u, std::size_t n, int dim, bool integer) {
  const double o[3] = {0.1, 0.2, -0.3}, a[3] = {0.48, 0.6, 0.64};
  std::vector<double> p;
  for (std::size_t i = 0; i < n; ++i) {
    const double t = integer ? std::floor(u() * 8) : u();
    for (int d = 0; d < dim; ++d) p.push_back(o[d] + t * a[d]);
  }
  return p;
}

std::vector<double> sphere(std::size_t m) {
  std::vector<double> p;
  for (std::size_t i = 0; i < m; ++i) {
    const double uu = double((i * 37) % 101) / 25 - 2, vv = double((i * 59) % 103) / 26 - 2;
    const double s = uu * uu + vv * vv + 1;
    p.push_back(2 * uu / s);
    p.push_back(2 * vv / s);
    p.push_back((uu * uu + vv * vv - 1) / s);
  }
  return p;
}

std::vector<double> with_copies(Rng& u, std::vector<double> p, int dim, std::size_t copies) {
  const std::size_t n = p.size() / std::size_t(dim);
  for (std::size_t k = 0; k < copies && n > 0; ++k) {
    const std::size_t i = u.below(n);
    for (int d = 0; d < dim; ++d) p.push_back(p[i * std::size_t(dim) + std::size_t(d)]);
  }
  return p;
}

constexpr int kAlphaKinds = 17;

/// Alpha input of kind `kind`: [x, y, z, w] rows and a cutoff.
std::vector<double> alpha_input(Rng& u, int kind, double& max_value) {
  static const double wmaxes[] = {1e-3, 1e-2, 0.1, 1};
  static const double scales[] = {1e-150, 1e-60, 1e60, 1e150, 3e153, 1e154, 1e200};
  static const double eps[] = {1e-14, 1e-12, 1e-10, 1e-8};
  static const double steps[] = {0.1, 0.3, 0.7, 1.1};
  static const double cutoffs[] = {1e-4, 1e-3, 1e-2, 0.1, 1};
  const std::size_t n = 1 + u.below(u() < 0.2 ? 6 : 120);
  std::vector<double> p, w;
  const auto weights = [&](std::size_t m, double wmax) {
    w.assign(m, 0);
    for (auto& x : w) x = wmax * u();
  };
  switch (kind) {
    case 0: p = uniform(u, n, 3, 1, 0); break;
    case 1: p = uniform(u, n, 3, 1, 0); weights(n, wmaxes[u.below(4)]); break;
    case 2: {
      const std::size_t side = 2 + u.below(5);
      const std::size_t count = 4 + u.below(120);
      p = lattice(u, side, 3, count, 1);
      if (u() < 0.5) {
        weights(p.size() / 3, 1);
        for (auto& x : w) x = std::floor(4 * x) / 4;
      }
      break;
    }
    case 3: {
      std::vector<double> base = uniform(u, n, 3, 1, 0);
      const std::size_t copies = 1 + u.below(12);
      p = with_copies(u, base, 3, copies);
      const std::size_t mode = u.below(3);
      w.assign(p.size() / 3, 0);
      for (auto& x : w) x = mode == 0 ? 0 : 0.01 * std::floor(3 * u());
      break;
    }
    case 4: p = plane(u, 3 + n / 2, false); if (u() < 0.5) weights(p.size() / 3, 0.02); break;
    case 5: p = plane(u, 4 + u.below(60), true); if (u() < 0.3) weights(p.size() / 3, 0.1); break;
    case 6: {
      p = line(u, 2 + n / 3, 3, u() < 0.5);
      const std::size_t mode = u.below(3);
      if (mode == 1) weights(p.size() / 3, 0.05);
      if (mode == 2) {
        weights(p.size() / 3, 1);
        for (auto& x : w) x = std::floor(2 * x) / 4;
      }
      break;
    }
    case 7: {
      const std::size_t m = 1 + u.below(8);
      for (std::size_t i = 0; i < m; ++i) p.insert(p.end(), {0.25, -1.0, 3.0});
      if (u() < 0.7) {
        weights(m, 1);
        for (auto& x : w) x = std::floor(4 * x) / 4;
      }
      break;
    }
    case 8: {
      const double s = scales[u.below(7)];
      p = uniform(u, 4 + u.below(40), 3, s, 0);
      if (u() < 0.3) weights(p.size() / 3, s * s);
      break;
    }
    case 9: p = uniform(u, n, 3, 1, 1e6 * std::floor(1 + 99 * u())); if (u() < 0.5) weights(n, 1e-3); break;
    case 10: {
      const std::size_t mode = u.below(3);
      const double e = eps[u.below(4)];
      if (mode == 0) {
        p = lattice(u, 3 + u.below(3), 3, 200, 1);
        for (auto& x : p) x += (u() - 0.5) * e;
      } else if (mode == 1) {
        p = uniform(u, n + 4, 3, 1, 0);
        for (std::size_t i = 2; i < p.size(); i += 3) p[i] *= e;
      } else {
        p = plane(u, 10 + n / 4, false);
        for (auto& x : p) x += (u() - 0.5) * e;
      }
      break;
    }
    case 11: p = sphere(4 + u.below(150)); break;
    case 12: {  // non-finite input (refused)
      p = uniform(u, 3 + u.below(20), 3, 1, 0);
      weights(p.size() / 3, 0.01);
      const double bad[] = {std::nan(""), kInf, -kInf};
      if (u() < 0.5) {
        const double v = bad[u.below(2)];
        w[u.below(w.size())] = v;
      } else {
        const double v = bad[u.below(3)];
        p[u.below(p.size())] = v;
      }
      break;
    }
    case 13: {
      p = uniform(u, 10 + n / 2, 3, 1, 0);
      weights(p.size() / 3, 0.01);
      const double v = 0.5 + 2 * u();
      w[u.below(w.size())] = v;
      break;
    }
    case 14: {
      p = uniform(u, 2 + u.below(10), 3, 1, 0);
      weights(p.size() / 3, 0.01);
      const double v = -0.5 * u() - 1e-300;
      w[u.below(w.size())] = v;
      break;
    }
    case 15: {
      const double step = steps[u.below(4)], off = 0.37 + 10 * std::floor(10 * u());
      const std::size_t side = 2 + u.below(4);
      const std::size_t count = 8 + u.below(60);
      p = lattice(u, side, 3, count, step);
      for (auto& x : p) x += off;
      if (u() < 0.4) {
        weights(p.size() / 3, 1);
        for (auto& x : w) x = step * step * std::floor(4 * x) / 8;
      }
      break;
    }
    default: {  // one site far heavier than the cloud is wide
      const std::size_t side = 2 + u.below(3);
      const std::size_t count = 8 + u.below(56);
      p = lattice(u, side, 3, count, 1);
      if (u() < 0.5)
        for (auto& x : p) x = x / 8 + 0.25;
      w.assign(p.size() / 3, 0);
      const std::size_t heavy = u.below(w.size());
      p[3 * heavy] += 0.125 * std::floor(8 * u());
      p[3 * heavy + 1] += 0.375;
      const double c = 1 + 3 * u();
      w[heavy] = c * std::ldexp(1.0, 2 * int(32 + u.below(480)));
      break;
    }
  }
  max_value = u() < 0.5 ? kInf : cutoffs[u.below(5)];
  const std::size_t m = p.size() / 3;
  std::vector<double> c(4 * m);
  for (std::size_t i = 0; i < m; ++i) {
    for (int d = 0; d < 3; ++d) c[4 * i + std::size_t(d)] = p[3 * i + std::size_t(d)];
    c[4 * i + 3] = w.empty() ? 0.0 : w[i];
  }
  return c;
}

constexpr int kDcechKinds = 11;

std::vector<double> dcech_input(Rng& u, int kind, int dim, double& max_radius, int& max_dim) {
  static const double scales[] = {1e-150, 1e-60, 1e60, 1e150, 1e154, 1.3e154, 2e154, 1e200};
  static const double eps[] = {1e-14, 1e-12, 1e-10, 1e-8};
  static const double steps[] = {0.1, 0.3, 0.7};
  static const double radii[] = {1e-3, 1e-2, 0.05, 0.1, 0.3, 1};
  const std::size_t n = 1 + u.below(u() < 0.2 ? 6 : 150);
  std::vector<double> p;
  switch (kind) {
    case 0: p = uniform(u, n, dim, 1, 0); break;
    case 1: {
      const std::size_t side = 2 + u.below(dim == 1 ? 30 : dim == 2 ? 10 : 5);
      const std::size_t count = 2 + u.below(150);
      const double step = u() < 0.5 ? 1 : 0.1;
      p = lattice(u, side, dim, count, step);
      break;
    }
    case 2: {
      std::vector<double> base = uniform(u, n, dim, 1, 0);
      const std::size_t copies = 1 + u.below(20);
      p = with_copies(u, base, dim, copies);
      break;
    }
    case 3: p = line(u, 2 + n / 3, dim, u() < 0.5); break;
    case 4: p = dim == 3 ? plane(u, 3 + n / 2, u() < 0.5) : lattice(u, 8, dim, 2 + u.below(60), 0.125); break;
    case 5: {
      const std::size_t m = 1 + u.below(6);
      for (std::size_t i = 0; i < m; ++i)
        for (int d = 0; d < dim; ++d) p.push_back(0.5 + d);
      break;
    }
    case 6: {
      const std::size_t m = 2 + u.below(30);
      const double s = scales[u.below(8)];
      p = uniform(u, m, dim, s, 0);
      break;
    }
    case 7: p = uniform(u, n, dim, 1, 1e6 * std::floor(1 + 99 * u())); break;
    case 8: {
      p = lattice(u, 4, dim, 60, 1);
      const double e = eps[u.below(4)];
      for (auto& x : p) x += (u() - 0.5) * e;
      break;
    }
    case 9: {
      if (dim == 3) {
        p = sphere(4 + u.below(100));
      } else {
        p = uniform(u, n, dim, 1, 0);
        if (!p.empty()) {
          const double v = u() < 0.5 ? std::nan("") : kInf;
          p[u.below(p.size())] = v;
        }
      }
      break;
    }
    default: {
      const std::size_t side = 3 + u.below(dim == 1 ? 20 : 5);
      const std::size_t count = 6 + u.below(80);
      const double step = steps[u.below(3)];
      p = lattice(u, side, dim, count, step);
      const double off = 0.37 + 10 * std::floor(10 * u());
      for (auto& x : p) x += off;
      break;
    }
  }
  const double r = u();
  max_radius = r < 0.4 ? kInf : r < 0.45 ? 0.0 : radii[u.below(6)];
  if (r < 0.6) {
    max_dim = 3;
  } else {
    max_dim = int(u.below(6));
    if (u() < 0.1) max_dim -= 1;
  }
  return p;
}

// ---- digests -------------------------------------------------------------------

std::uint64_t input_digest(const std::vector<double>& p, int dim, double cutoff, int max_dim) {
  Fnv h;
  h.u64(std::uint64_t(dim));
  h.u64(p.size());
  for (const double x : p) h.f64(x);
  h.f64(cutoff);
  h.u64(std::uint64_t(std::int64_t(max_dim)));
  return h.h;
}

std::uint64_t filtration_digest(const tdageom::AlphaFiltration& f, const tdageom::AlphaFiltrationOrder& o,
                                std::size_t repairs, std::size_t merged) {
  Fnv h;
  h.u64(std::uint64_t(std::int64_t(f.dimension)));
  for (int d = 0; d < 4; ++d) {
    h.u64(f.simplices[d].size());
    for (const int v : f.simplices[d]) h.u64(std::uint64_t(std::uint32_t(v)));
    h.u64(f.facets[d].size());
    for (const std::uint32_t x : f.facets[d]) h.u64(x);
    h.u64(f.values[d].size());
    for (const double x : f.values[d]) h.f64(x);
  }
  for (int d = 0; d < 5; ++d) h.u64(o.base[d]);
  h.u64(o.order.size());
  for (const std::uint32_t x : o.order) h.u64(x);
  h.u64(o.rank.size());
  for (const std::uint32_t x : o.rank) h.u64(x);
  h.u64(repairs);
  h.u64(merged);
  return h.h;
}

std::string pairs_digest(const tdageom::AlphaFiltration& f, const tdageom::AlphaFiltrationOrder& o, int field) {
  const std::vector<tdageom::DiagramPair> dg =
      tdageom::persistence_diagram(tdageom::AlphaOrderedView(f, o), field);
  Fnv h;
  h.u64(dg.size());
  for (const auto& p : dg) {
    h.u64(std::uint64_t(p.dimension));
    h.f64(p.birth);
    h.f64(p.death);
  }
  char b[32];
  std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(h.h));
  return b;
}

std::uint32_t status_of(const std::exception& e) {
  if (dynamic_cast<const std::invalid_argument*>(&e) || dynamic_cast<const std::domain_error*>(&e)) return 1;
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  const int alpha_cases = argc > 1 ? std::atoi(argv[1]) : 1700;
  const int dcech_cases = argc > 2 ? std::atoi(argv[2]) : 1650;
  std::printf("# C++ weighted alpha and Delaunay-Cech builders (test/native oracles) on the seeded corpus of\n");
  std::printf("# benchmarks/alpha_dcech/record_cpp.cpp; read by rust/tda-core/tests/alpha_dcech_fixtures.rs\n");
  Rng ua(0xa1fa0f1c5ull);
  for (int c = 0; c < alpha_cases; ++c) {
    const int kind = c % kAlphaKinds;
    double max_value = 0;
    const std::vector<double> coords = alpha_input(ua, kind, max_value);
    std::printf("alpha %d %d %016llx ", c, kind,
                static_cast<unsigned long long>(input_digest(coords, 4, max_value, 3)));
    try {
      const tdageom::AlphaFiltration f = tdageom::weighted_alpha_filtration_3d(coords);
      const tdageom::AlphaFiltrationOrder o = tdageom::filtration_order(f, max_value);
      std::printf("ok %016llx %s %s\n", static_cast<unsigned long long>(filtration_digest(f, o, 0, 0)),
                  pairs_digest(f, o, 2).c_str(), c % 3 == 0 ? pairs_digest(f, o, 3).c_str() : "-");
    } catch (const std::exception& e) {
      std::printf("err %u %s\n", status_of(e), e.what());
    }
  }
  Rng ud(0xdcec0f1c5ull);
  for (int c = 0; c < dcech_cases; ++c) {
    const int dim = 1 + c % 3;
    const int kind = (c / 3) % kDcechKinds;
    double max_radius = 0;
    int max_dim = 3;
    const std::vector<double> p = dcech_input(ud, kind, dim, max_radius, max_dim);
    std::printf("dcech %d %d %016llx ", c, kind,
                static_cast<unsigned long long>(input_digest(p, dim, max_radius, max_dim)));
    try {
      const tdageom::DelaunayCechFiltration dc = tdageom::delaunay_cech_filtration(p, dim);
      const tdageom::AlphaFiltrationOrder o = tdageom::delaunay_cech_order(dc.filtration, max_radius, max_dim);
      std::printf("ok %016llx %s %s\n",
                  static_cast<unsigned long long>(filtration_digest(dc.filtration, o, dc.repairs, dc.merged_points)),
                  pairs_digest(dc.filtration, o, 2).c_str(), c % 3 == 0 ? pairs_digest(dc.filtration, o, 3).c_str() : "-");
    } catch (const std::exception& e) {
      std::printf("err %u %s\n", status_of(e), e.what());
    }
  }
  return 0;
}
