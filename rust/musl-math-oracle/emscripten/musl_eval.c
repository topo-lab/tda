/*
 * Evaluates Emscripten's musl exp, log, pow and hypot on the corpus that
 * `cargo run --example record -- corpus <dir>` wrote: reads <dir>/<name>.args
 * (f64, little-endian, one or two per case) and writes <dir>/<name>.musl (the
 * result's bits, u64 little-endian). Built and run by record.sh.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double *read_all(const char *path, size_t *n)
{
	FILE *f = fopen(path, "rb");
	if (!f) { perror(path); exit(1); }
	fseek(f, 0, SEEK_END);
	long bytes = ftell(f);
	fseek(f, 0, SEEK_SET);
	double *v = malloc(bytes);
	if (fread(v, 1, bytes, f) != (size_t)bytes) { perror(path); exit(1); }
	fclose(f);
	*n = bytes / sizeof(double);
	return v;
}

static void run(const char *dir, const char *name, int arity)
{
	char in[4096], out[4096];
	size_t n;
	snprintf(in, sizeof in, "%s/%s.args", dir, name);
	snprintf(out, sizeof out, "%s/%s.musl", dir, name);
	double *a = read_all(in, &n);
	size_t cases = n / arity;
	uint64_t *r = malloc(cases * sizeof(uint64_t));
	for (size_t i = 0; i < cases; i++) {
		double x = a[arity * i], y = arity == 2 ? a[arity * i + 1] : 0, v;
		if (!strcmp(name, "exp")) v = exp(x);
		else if (!strcmp(name, "log")) v = log(x);
		else if (!strcmp(name, "pow")) v = pow(x, y);
		else v = hypot(x, y);
		memcpy(&r[i], &v, sizeof v);
	}
	FILE *f = fopen(out, "wb");
	if (!f || fwrite(r, sizeof(uint64_t), cases, f) != cases) { perror(out); exit(1); }
	fclose(f);
	printf("%s: %zu cases\n", name, cases);
	free(a);
	free(r);
}

int main(int argc, char **argv)
{
	if (argc != 2) { fprintf(stderr, "usage: musl_eval <dir>\n"); return 2; }
	run(argv[1], "exp", 1);
	run(argv[1], "log", 1);
	run(argv[1], "pow", 2);
	run(argv[1], "hypot", 2);
	return 0;
}
