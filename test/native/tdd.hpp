// Minimal zero-dependency test harness for native C++ TDD.
#pragma once
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace tdd {

struct Test {
  std::string name;
  std::function<void()> fn;
};

inline std::vector<Test>& registry() {
  static std::vector<Test> tests;
  return tests;
}

struct Registrar {
  Registrar(const std::string& name, std::function<void()> fn) {
    registry().push_back({name, std::move(fn)});
  }
};

inline int failures = 0;
inline const char* current_test = "";

inline void check(bool cond, const char* expr, const char* file, int line) {
  if (!cond) {
    ++failures;
    std::printf("  FAIL %s — %s (%s:%d)\n", current_test, expr, file, line);
  }
}

inline void check_close(double a, double b, double tol, const char* expr,
                        const char* file, int line) {
  if (!(std::fabs(a - b) <= tol)) {
    ++failures;
    std::printf("  FAIL %s — %s: %.17g vs %.17g (tol %.3g) (%s:%d)\n",
                current_test, expr, a, b, tol, file, line);
  }
}

inline int run_all() {
  int ran = 0;
  for (const auto& t : registry()) {
    current_test = t.name.c_str();
    const int before = failures;
    try {
      t.fn();
    } catch (const std::exception& e) {
      ++failures;
      std::printf("  THROW %s — %s\n", t.name.c_str(), e.what());
    }
    std::printf("%s %s\n", failures == before ? "ok" : "FAILED", t.name.c_str());
    ++ran;
  }
  std::printf("%d test(s), %d failure(s)\n", ran, failures);
  return failures == 0 ? 0 : 1;
}

}  // namespace tdd

#define TEST(name)                                                    \
  static void tdd_fn_##name();                                        \
  static tdd::Registrar tdd_reg_##name(#name, tdd_fn_##name);         \
  static void tdd_fn_##name()

#define CHECK(cond) tdd::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_THROWS(expr)                                            \
  do {                                                                \
    bool tdd_threw = false;                                           \
    try {                                                             \
      (void)(expr);                                                   \
    } catch (const std::exception&) {                                 \
      tdd_threw = true;                                               \
    }                                                                 \
    tdd::check(tdd_threw, "throws: " #expr, __FILE__, __LINE__);      \
  } while (0)
#define CHECK_CLOSE(a, b, tol) \
  tdd::check_close((a), (b), (tol), #a " ≈ " #b, __FILE__, __LINE__)

int main() { return tdd::run_all(); }
