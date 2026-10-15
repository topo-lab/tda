// The binary128 operations of the coupled alpha builder, as Emscripten
// computes them for `long double`, on operand records written by
// `coupled_alpha_differential ops-gen` (rust/tda-core/examples). Each record
// is one byte naming the operation and two little-endian 16-byte operands;
// the output holds one 16-byte result per record. The operations and their
// numbering follow OPS in coupled_alpha_differential.rs. Built by build.sh
// with the module's compile flags (scripts/build_ph.sh).
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static long double ld(const unsigned char* p) {
  long double x;
  memcpy(&x, p, 16);
  return x;
}

int main(int argc, char** argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: %s <ops.bin> <results.bin>\n", argv[0]);
    return 2;
  }
  _Static_assert(sizeof(long double) == 16, "binary128 long double expected");
  FILE* in = fopen(argv[1], "rb");
  FILE* out = fopen(argv[2], "wb");
  if (!in || !out) {
    perror("open");
    return 2;
  }
  // The constants the builder and musl's hypotl use, for the record.
  const long double tolerance = 1e-12L, split = 0x1p57L + 1;
  unsigned char bits[16];
  memcpy(bits, &tolerance, 16);
  fprintf(stderr, "1e-12L = 0x");
  for (int i = 15; i >= 0; --i) fprintf(stderr, "%02x", bits[i]);
  memcpy(bits, &split, 16);
  fprintf(stderr, ", 0x1p57L + 1 = 0x");
  for (int i = 15; i >= 0; --i) fprintf(stderr, "%02x", bits[i]);
  fprintf(stderr, "\n");

  unsigned char rec[33];
  size_t n = 0;
  while (fread(rec, 1, 33, in) == 33) {
    const long double a = ld(rec + 1), b = ld(rec + 17);
    long double r = 0;
    unsigned char res[16] = {0};
    switch (rec[0]) {
      case 0: r = a + b; break;
      case 1: r = a - b; break;
      case 2: r = a * b; break;
      case 3: r = a / b; break;
      case 4: r = sqrtl(a); break;
      case 5: r = hypotl(a, b); break;
      case 6: {
        double d;
        memcpy(&d, rec + 1, 8);
        r = (long double)d;
        break;
      }
      case 9: r = fabsl(a); break;
      default: break;
    }
    if (rec[0] == 7) {
      const double d = (double)a;
      memcpy(res, &d, 8);
    } else if (rec[0] == 8) {
      res[0] = (unsigned char)((a < b) | (a == b) << 1 | (a > b) << 2 | (a <= b) << 3 | (a >= b) << 4 |
                               (isunordered(a, b) ? 1 : 0) << 5);
    } else if (rec[0] == 10) {
      res[0] = isfinite(a) ? 1 : 0;
    } else {
      memcpy(res, &r, 16);
    }
    fwrite(res, 1, 16, out);
    ++n;
  }
  fclose(in);
  fclose(out);
  fprintf(stderr, "%zu records\n", n);
  return 0;
}
