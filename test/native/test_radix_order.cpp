// Native TDD for detail_alpha::radix_sort_by_key (alpha_complex.hpp, the oracle of the Rust port (src/geom until 2026-10-15)),
// the sort behind the filtration order of the alpha and Delaunay–Čech
// builders (filtration_order).
//
// Since 2026-10-05 it picks a strategy by size (insertion sort up to 64 keys,
// 8-bit LSD passes below 2^16 keys, 16-bit passes above) instead of always
// running 16-bit passes. Every strategy must give the permutation of a
// stable sort by key, which is what the order of the builders' output rests
// on (test/alpha_oracle.test.mjs and test/delaunay_cech.test.mjs pin the
// order end to end).
//
// Failure list, written before the change:
//   R1 the insertion sort not stable (equal keys swapped), or off by one at
//      the 64-key boundary
//   R2 a varying digit skipped, or a constant one not skipped and mis-scattered
//      (keys that differ only in the top or only in the bottom digit)
//   R3 the 16-bit branch (2^16 keys and more) differing from the 8-bit one
//   R4 duplicates reordered across passes (stability of the scatter)
//   R5 all keys equal, two keys, one key
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

#include "alpha_complex.hpp"
#include "tdd.hpp"

namespace {

bool matches_stable_sort(std::vector<std::uint64_t> keys) {
  std::vector<std::uint32_t> ids(keys.size());
  std::iota(ids.begin(), ids.end(), 0u);
  std::vector<std::uint32_t> want = ids;
  std::stable_sort(want.begin(), want.end(), [&](std::uint32_t a, std::uint32_t b) { return keys[a] < keys[b]; });
  std::vector<std::uint64_t> k = keys;
  std::vector<std::uint32_t> got = ids;
  tdageom::detail_alpha::radix_sort_by_key(k, got);
  if (got != want) return false;
  for (std::size_t i = 0; i < k.size(); ++i)
    if (k[i] != keys[got[i]]) return false;
  return true;
}

std::vector<std::uint64_t> random_keys(std::mt19937_64& rng, std::size_t n, std::uint64_t mask, std::size_t distinct) {
  std::vector<std::uint64_t> pool(distinct);
  for (auto& v : pool) v = rng() & mask;
  std::uniform_int_distribution<std::size_t> pick(0, distinct - 1);
  std::vector<std::uint64_t> out(n);
  for (auto& v : out) v = pool[pick(rng)];
  return out;
}

}  // namespace

TEST(tiny_and_constant_inputs_R5) {
  CHECK(matches_stable_sort({}));
  CHECK(matches_stable_sort({7}));
  CHECK(matches_stable_sort({9, 3}));
  CHECK(matches_stable_sort({3, 3}));
  CHECK(matches_stable_sort(std::vector<std::uint64_t>(200, 42)));
  CHECK(matches_stable_sort(std::vector<std::uint64_t>(70000, 42)));
}

TEST(insertion_sort_boundary_R1) {
  std::mt19937_64 rng(1);
  for (std::size_t n : {2u, 3u, 17u, 63u, 64u, 65u, 66u, 128u}) {
    for (std::size_t distinct : {1u, 2u, 5u, 1000u}) CHECK(matches_stable_sort(random_keys(rng, n, ~0ull, distinct)));
  }
}

TEST(digits_that_vary_R2) {
  std::mt19937_64 rng(2);
  for (std::size_t n : {100u, 5000u, 70000u}) {
    CHECK(matches_stable_sort(random_keys(rng, n, 0xFFull << 56, 50)));      // top byte only
    CHECK(matches_stable_sort(random_keys(rng, n, 0xFFull, 50)));            // bottom byte only
    CHECK(matches_stable_sort(random_keys(rng, n, 0xF0F0F0F0F0F0F0F0ull, 400)));
    CHECK(matches_stable_sort(random_keys(rng, n, 0x8000000000000001ull, 4)));
  }
}

TEST(both_widths_R3_R4) {
  std::mt19937_64 rng(3);
  for (std::size_t n : {65535u, 65536u, 65537u, 200000u}) {
    CHECK(matches_stable_sort(random_keys(rng, n, ~0ull, n)));
    CHECK(matches_stable_sort(random_keys(rng, n, ~0ull, 100)));
  }
  for (std::size_t n : {1000u, 20000u}) {
    CHECK(matches_stable_sort(random_keys(rng, n, ~0ull, n / 3)));
  }
  // the keys of a real filtration: order_key of doubles with ties and both zeros
  std::vector<std::uint64_t> keys;
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  for (int i = 0; i < 30000; ++i) {
    double v = i % 7 == 0 ? 0.0 : (i % 11 == 0 ? -0.0 : u(rng));
    if (i % 5 == 0) v = 0.25;
    keys.push_back(tdageom::detail_alpha::order_key(v));
  }
  CHECK(matches_stable_sort(keys));
}
