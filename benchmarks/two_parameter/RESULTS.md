# Two-parameter persistence: results of 2026-11-13

Protocol, inputs and checks: [README.md](README.md). Produced by `compare.py`
at commits 8e1e31e7 (H₁) and bb42a3f3 (H₂) of the branch `feat/two-parameter`;
the code timed for H₁ is the same in both.

## Run

- Machine: Apple M2 Ultra, 24 logical CPUs, macOS 26.6.2. Rust 1.98.1, Node v24.4.0.
- **Load: the 1-minute load average was between 55 and 101 during these runs**
  (other jobs on the machine). The repository's benchmark rule asks for a load
  under 18, so these numbers are provisional and must be taken again on a
  quiet machine before they are quoted outside. Under this load a single
  thread is slowed by an unknown factor that differs from run to run: our own
  time for 300 points was 3.8 ms in two earlier runs and 8.4 ms in the run
  below. The gaps to the other programs are two to three orders of magnitude,
  far outside that noise; the ratios themselves are not precise.
- Other programs: 2pac 7dee7ddd, RIVET console 1.1.0 (32ce9e80), mpfree
  95a75e1e (sequential build; its OpenMP build ended with SIGBUS in most runs
  here), all built Release, -O3, Apple clang 21.
- Best of 3 runs at 100 points, of 2 at 200, one run at 300 and 500 (H₁); best
  of 2 for H₂.
- Every row below has the same output as ours by the check its program
  allows (README, Checks).

## H₁ of the function-Rips bifiltration

Times in milliseconds. "Fastest other" is the fastest configuration of any
other program on that input; the last column is that time over ours (native).

| points | triangles | ours, native | ours, WebAssembly | ours, general route | 2pac cohomology | 2pac homology | mpfree | RIVET | fastest other | ours is |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 100 | 161,700 | 0.50 | 0.86 | 49 | 74 | 524 | 280 | 967 | 2pac cohomology, 1 thread | 148× faster |
| 200 | 1,313,400 | 1.67 | 3.04 | 1,365 | 708 | 6,026 | 5,150 | 14,832 | 2pac cohomology | 424× faster |
| 300 | 4,455,100 | 8.35 | 14.4 | 5,922 | 3,867 | 38,056 | 40,410 | 63,121 | 2pac cohomology | 463× faster |
| 500 | 20,708,500 | 23.0 | 30.3 | not run | 23,865 | not run | not run | not run | 2pac cohomology, 1 thread | 1,039× faster |

- 2pac and mpfree columns: the better of the two configurations measured
  (2pac with its threads or with one; mpfree with or without `--clearing`).
- "General route" is our reduction of the explicit complex with all its
  triangles, the route a bifiltration without geometry takes: at 100 points
  it is faster than every other program, at 200 and 300 points 2pac's
  cohomology route is faster (708 ms against 1,365 ms; 3,867 ms against
  5,922 ms). It was measured at 629 ms for 200 points in a separate run.
- The WebAssembly module takes 1.3 to 1.8 times the native time.

Ours alone, native, one thread, same kind of input (run separately):

| points | triangles | H₁ presentation |
|---:|---:|---:|
| 1,000 | 166,167,000 | 54 ms |
| 2,000 | 1,331,334,000 | 369 ms |
| 4,000 | 10,658,668,000 | 2.33 s |

## H₂ of the function-Rips bifiltration

| points | tetrahedra | ours, native | ours, WebAssembly | 2pac cohomology | 2pac homology | ours is |
|---:|---:|---:|---:|---:|---:|---|
| 60 | 487,635 | 3.28 | 5.22 | 328 | 2,308 | 100× faster |
| 100 | 3,921,225 | 24.9 | 32.0 | 2,637 | 22,384 | 106× faster |

RIVET and mpfree were not run for H₂ (they would read every tetrahedron).

## What these numbers do not show

- One family of inputs (a noisy circle with outliers in the plane, a
  codensity function, no distance threshold). Other dimensions and tied
  function values were timed for our code only (1,000 points in dimensions 3,
  6 and 10: 63 to 99 ms), not for the others.
- The function-Rips routes are where the gap comes from: they cancel most of
  the complex from the distances before any matrix exists. On an explicit
  chain complex without geometry (the general route) the gap to 2pac is
  small or negative, as the table shows.
- Degree-Rips has no such route yet: 100 points in degree 1 take about 6 s.
- multipers and Persistable were not measured.
- Memory was not measured.

## Raw output

As printed, except the last line of the 300-point block, where the script
printed a placeholder number for a run that ended without a timer line.

```
n=100 triangles=161700 generators=19 relations=28 load=61
         0.500 ms                  reference                     ours, native: points to minimal presentation, 1 thread
        49.237 ms                  same output (exact)           ours, native, general route: explicit complex to minimal presentation, 1 thread
         0.858 ms       1.7x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
        85.000 ms     169.9x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
        74.000 ms     147.9x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
       582.000 ms    1163.4x ours  same output (6 digits)        2pac homology route (its threads)
       524.000 ms    1047.5x ours  same output (6 digits)        2pac homology route, OMP_NUM_THREADS=1
       967.000 ms    1933.0x ours  same output (7 digits)        RIVET console, 1 thread(s) (presentation steps only, complex construction excluded)
       290.000 ms     579.7x ours  same output (exact)           mpfree sequential (chunk; algorithm timer, no file I/O)
       280.000 ms     559.7x ours  same output (exact)           mpfree sequential --clearing
n=200 triangles=1313400 generators=28 relations=49 load=55
         1.670 ms                  reference                     ours, native: points to minimal presentation, 1 thread
      1365.000 ms                  same output (exact)           ours, native, general route: explicit complex to minimal presentation, 1 thread
         3.041 ms       1.8x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
       708.000 ms     424.0x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
       779.000 ms     466.5x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
      6402.000 ms    3833.5x ours  same output (6 digits)        2pac homology route (its threads)
      6026.000 ms    3608.4x ours  same output (6 digits)        2pac homology route, OMP_NUM_THREADS=1
     14832.000 ms    8881.4x ours  same output (7 digits)        RIVET console, 1 thread(s) (presentation steps only, complex construction excluded)
      5150.000 ms    3083.8x ours  same output (exact)           mpfree sequential (chunk; algorithm timer, no file I/O)
      7990.000 ms    4784.4x ours  same output (exact)           mpfree sequential --clearing
n=300 triangles=4455100 generators=55 relations=88 load=101
         8.353 ms                  reference                     ours, native: points to minimal presentation, 1 thread
      5922.000 ms                  same output (exact)           ours, native, general route: explicit complex to minimal presentation, 1 thread
        14.390 ms       1.7x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
      3867.000 ms     462.9x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
      6603.000 ms     790.5x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
     38056.000 ms    4556.0x ours  same output (6 digits)        2pac homology route (its threads)
     47851.000 ms    5728.6x ours  same output (6 digits)        2pac homology route, OMP_NUM_THREADS=1
     63121.000 ms    7556.7x ours  same output (7 digits)        RIVET console, 1 thread(s) (presentation steps only, complex construction excluded)
     40410.000 ms    4837.8x ours  same output (exact)           mpfree sequential (chunk; algorithm timer, no file I/O)
  (no time)                        failed                        mpfree sequential --clearing
n=500 triangles=20708500 generators=122 relations=171 load=79
        22.962 ms                  reference                     ours, native: points to minimal presentation, 1 thread
        30.348 ms       1.3x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
     29443.000 ms    1282.2x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
     23865.000 ms    1039.3x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
n=60 degree=2 triangles=34220 generators=3 relations=6 load=89
         3.277 ms                  reference                     ours, native: points to minimal presentation, 1 thread
         5.221 ms       1.6x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
       345.000 ms     105.3x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
       328.000 ms     100.1x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
      2308.000 ms     704.3x ours  same output (6 digits)        2pac homology route (its threads)
      2431.000 ms     741.8x ours  same output (6 digits)        2pac homology route, OMP_NUM_THREADS=1
n=100 degree=2 triangles=161700 generators=8 relations=15 load=68
        24.875 ms                  reference                     ours, native: points to minimal presentation, 1 thread
        32.031 ms       1.3x ours  same sizes                    ours, WebAssembly in Node: points to minimal presentation
      2637.000 ms     106.0x ours  same output (6 digits)        2pac cohomology route, coned (its threads)
      3800.000 ms     152.8x ours  same output (6 digits)        2pac cohomology route, coned, OMP_NUM_THREADS=1
     24490.000 ms     984.5x ours  same output (6 digits)        2pac homology route (its threads)
     22384.000 ms     899.9x ours  same output (6 digits)        2pac homology route, OMP_NUM_THREADS=1
```
