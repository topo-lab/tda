"""Build a native oracle from the baseline's own parser, checks and engine.

Usage: python3 benchmarks/rust_zigzag/build_native.py BEFORE_CHECKOUT OUTPUT_DIR
The baseline must be 333ecb76; no third-party source is used.
"""
import pathlib
import subprocess
import sys

before, out = map(pathlib.Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
assert subprocess.check_output(
    ["git", "-C", str(before), "rev-parse", "HEAD"], text=True
).strip().startswith("333ecb76")
source = (before / "src/persistent_cohomology.cpp").read_text()
descriptor = source[source.index("struct ZigzagOperation {"):source.index("//-----------------------------------------------------------------------------", source.index("struct ZigzagOperation {"))]
checks = source[source.index("void checkMonotoneFiltration("):source.index("}  // namespace", source.index("void checkMonotoneFiltration("))]
parser = source[source.index("std::vector<ZigzagOperation> zigzagOperationsOf("):source.index("/// A copy of `values`", source.index("std::vector<ZigzagOperation> zigzagOperationsOf("))]
parser = parser.replace("const emscripten::val& data_in", "const std::vector<double>& data")
parser = parser.replace("  const std::vector<double> data = emscripten::convertJSArrayToNumberVector<double>(data_in);\n", "")
runner = r'''
#include <chrono>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <libproc.h>
#include <unistd.h>
#include "zigzag_fast.hpp"
DESCRIPTOR
CHECKS
PARSER
// This process's CPU cycles and retired instructions so far, which time
// spent waiting for a core does not count.
std::pair<std::uint64_t, std::uint64_t> counters() {
  rusage_info_v4 info{};
  if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4, reinterpret_cast<rusage_info_t*>(&info)) != 0) std::abort();
  return {info.ri_cycles, info.ri_instructions};
}
struct Frame { bool values; std::vector<double> records; };
std::pair<std::vector<double>, std::vector<double>> run(const Frame& f) {
  const auto ops = zigzagOperationsOf(f.records);
  if (f.values) checkMonotoneFiltration(ops);
  const auto bars = tda_zigzag_fast::compute(ops);
  std::vector<double> indices, values;
  for (const auto& b : bars) {
    indices.insert(indices.end(), {double(b.dimension), double(b.birth_index), double(b.death_index)});
    if (f.values) {
      double birth = ops[b.birth_index].filtration;
      double death = b.death_index < 0 ? std::numeric_limits<double>::infinity() : ops[b.death_index].filtration;
      if (birth > death) std::swap(birth, death);
      if (death - birth > 0) values.insert(values.end(), {double(b.dimension), birth, death});
    }
  }
  return {indices, values};
}
void bits(const std::vector<double>& v) {
  for (double x : v) { std::uint64_t u; std::memcpy(&u, &x, 8); std::cout << std::hex << std::setfill('0') << std::setw(16) << u; }
}
int main(int argc, char** argv) {
  std::ifstream in(argv[1], std::ios::binary);
  std::vector<Frame> frames;
  std::uint64_t values, n;
  while (in.read(reinterpret_cast<char*>(&values), 8)) {
    if (!in.read(reinterpret_cast<char*>(&n), 8)) return 2;
    Frame f{bool(values), std::vector<double>(n)};
    if (!in.read(reinterpret_cast<char*>(f.records.data()), n * 8)) return 2;
    frames.push_back(std::move(f));
  }
  const int repetitions = argc > 2 ? std::stoi(argv[2]) : 0;
  for (const auto& f : frames) {
    try {
      auto r = run(f);
      if (repetitions) {
        const auto before = counters();
        const auto start = std::chrono::steady_clock::now();
        for (int j = 0; j < repetitions; ++j) r = run(f);
        const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        const auto after = counters();
        std::cout << std::dec << std::setprecision(17) << elapsed / repetitions << ' '
                  << double(after.first - before.first) / repetitions << ' '
                  << double(after.second - before.second) / repetitions << '\n';
      } else { std::cout << "ok "; bits(r.first); std::cout << ' '; bits(r.second); std::cout << '\n'; }
    } catch (const std::exception& e) {
      std::cout << "error ";
      for (const unsigned char c : std::string(e.what())) std::cout << std::hex << std::setfill('0') << std::setw(2) << unsigned(c);
      std::cout << '\n';
    }
  }
}
'''
for key, value in [("DESCRIPTOR", descriptor), ("CHECKS", checks), ("PARSER", parser)]:
    runner = runner.replace(key, value)
(out / "oracle.cpp").write_text(runner)
subprocess.run(
    ["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-I", str(before / "src/geom"),
     str(out / "oracle.cpp"), "-o", str(out / "cpp")], check=True
)
