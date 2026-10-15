// Runs the C++ coupled alpha builder (test/native/coupled_alpha_2d.hpp, the
// code the module ran before the Rust port) on a corpus and writes every
// simplex's vertex mask and value, for `coupled_alpha_differential compare`
// (rust/tda-core/examples). build.sh compiles it with Emscripten and the
// module's flags, linked with the Rust static library first as the module
// was, so `long double` is binary128 with the module's soft-float routines.
//
// Input record (little endian): u32 n, u32 max_dim, f64 cutoff, 2n f64
// coordinates, n u8 colours. Output record: i32 status (0 ok, 1
// invalid_argument, 2 another exception); ok: u32 count, then count x (u32
// mask, f64 value); error: u32 length, then the message bytes.
#include "../coupled_alpha_2d.hpp"

#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
template <class T> bool get(std::FILE* f, T& v) { return std::fread(&v, sizeof v, 1, f) == 1; }
template <class T> void put(std::FILE* f, const T& v) { std::fwrite(&v, sizeof v, 1, f); }
}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <corpus.bin> <out.bin>\n", argv[0]);
    return 2;
  }
  std::FILE* in = std::fopen(argv[1], "rb");
  std::FILE* out = std::fopen(argv[2], "wb");
  if (!in || !out) {
    std::perror("open");
    return 2;
  }
  static_assert(std::numeric_limits<long double>::digits == 113, "binary128 long double expected");
  std::uint32_t n = 0, max_dim = 0;
  std::size_t records = 0;
  while (get(in, n)) {
    double cutoff = 0;
    get(in, max_dim);
    get(in, cutoff);
    std::vector<double> coords(2 * std::size_t(n));
    for (auto& c : coords) get(in, c);
    std::vector<int> colors(n);
    for (auto& c : colors) {
      std::uint8_t b = 0;
      get(in, b);
      c = b;
    }
    std::int32_t status = 0;
    std::string message;
    std::vector<tdageom::CoupledAlphaSimplex> result;
    try {
      result = tdageom::coupled_alpha_complex_2d(coords, colors, cutoff, int(max_dim));
    } catch (const std::invalid_argument& e) {
      status = 1;
      message = e.what();
    } catch (const std::exception& e) {
      status = 2;
      message = e.what();
    }
    put(out, status);
    if (status == 0) {
      put(out, std::uint32_t(result.size()));
      for (const auto& s : result) {
        std::uint32_t mask = 0;
        for (int v : s.vertices) mask |= std::uint32_t(1) << v;
        put(out, mask);
        put(out, s.filtration);
      }
    } else {
      put(out, std::uint32_t(message.size()));
      std::fwrite(message.data(), 1, message.size(), out);
    }
    ++records;
  }
  std::fclose(in);
  std::fclose(out);
  std::fprintf(stderr, "%zu records\n", records);
  return 0;
}
