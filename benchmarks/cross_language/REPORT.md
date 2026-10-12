| Function | Size | Comparator | ms | vs wasm × | vs native × |
|---|---:|---|---:|---:|---:|
| zigzag | 15 | wasm | 0.00477976 | 1 | 1.67 |
| zigzag | 15 | native | 0.00287051 | 0.601 | 1 |
| zigzag | 15 | dionysus | 0.00425595 | 0.89 | 1.48 |
| zigzag | 100 | wasm | 0.366183 | 1 | 2.78 |
| zigzag | 100 | native | 0.131555 | 0.359 | 1 |
| zigzag | 100 | dionysus | 1.71537 | 4.68 | 13 |
| zigzag | 400 | wasm | 9.7605 | 1 | 2.11 |
| zigzag | 400 | native | 4.61561 | 0.473 | 1 |
| zigzag | 400 | dionysus | 96.7009 | 9.91 | 21 |
| rips | 10 | wasm | 0.00245593 | 1 | 1.65 |
| rips | 10 | native | 0.00148693 | 0.605 | 1 |
| rips | 10 | gudhi | 0.0187317 | 7.63 | 12.6 |
| rips | 10 | ripser | 0.00393851 | 1.6 | 2.65 |
| rips | 10 | julia | 0.0175564 | 7.15 | 11.8 |
| rips | 10 | R-TDA | 0.0359712 | 14.6 | 24.2 |
| rips | 10 | R-TDAstats | excluded: output agreement failed; excluded from rankings | — | — |
| rips | 10 | topojs | 0.0264239 | 10.8 | 17.8 |
| ripsComplex | 10 | wasm | 0.00934094 | 1 | 1.17 |
| ripsComplex | 10 | native | 0.00798503 | 0.855 | 1 |
| ripsComplex | 10 | gudhi | 0.0276054 | 2.96 | 3.46 |
| rips | 200 | wasm | 0.358924 | 1 | 1.31 |
| rips | 200 | native | 0.273542 | 0.762 | 1 |
| rips | 200 | gudhi | 4.04515 | 11.3 | 14.8 |
| rips | 200 | ripser | 1.35826 | 3.78 | 4.97 |
| rips | 200 | julia | 1.64124 | 4.57 | 6 |
| rips | 200 | R-TDA | 3.5 | 9.75 | 12.8 |
| rips | 200 | R-TDAstats | excluded: output agreement failed; excluded from rankings | — | — |
| rips | 200 | topojs | 7.59854 | 21.2 | 27.8 |
| ripsComplex | 200 | wasm | 2.25682 | 1 | 1.01 |
| ripsComplex | 200 | native | 2.23566 | 0.991 | 1 |
| ripsComplex | 200 | gudhi | 10.7802 | 4.78 | 4.82 |
| rips | 2000 | wasm | 7.46994 | 1 | 1.23 |
| rips | 2000 | native | 6.06875 | 0.812 | 1 |
| rips | 2000 | gudhi | 142.892 | 19.1 | 23.5 |
| rips | 2000 | ripser | 35.2137 | 4.71 | 5.8 |
| rips | 2000 | julia | 83.9734 | 11.2 | 13.8 |
| rips | 2000 | R-TDA | 104 | 13.9 | 17.1 |
| rips | 2000 | R-TDAstats | excluded: output agreement failed; excluded from rankings | — | — |
| rips | 2000 | topojs | 390.166 | 52.2 | 64.3 |
| ripsComplex | 2000 | wasm | 81.5887 | 1 | 0.833 |
| ripsComplex | 2000 | native | 97.9309 | 1.2 | 1 |
| ripsComplex | 2000 | gudhi | 556.854 | 6.83 | 5.69 |
| persistence | 10 | wasm | 0.0400981 | 1 | 1.21 |
| persistence | 10 | native | 0.0331558 | 0.827 | 1 |
| persistence | 10 | gudhi | 0.0551767 | 1.38 | 1.66 |
| persistence | 10 | phat | 0.0154812 | 0.386 | 0.467 |
| persistence | 10 | lophat | 0.0457461 | 1.14 | 1.38 |
| persistence | 200 | wasm | 9.52362 | 1 | 1.35 |
| persistence | 200 | native | 7.04682 | 0.74 | 1 |
| persistence | 200 | gudhi | 31.8831 | 3.35 | 4.52 |
| persistence | 200 | phat | 14.0095 | 1.47 | 1.99 |
| persistence | 200 | lophat | 31.7465 | 3.33 | 4.51 |
| persistence | 2000 | wasm | 415.463 | 1 | 1.31 |
| persistence | 2000 | native | 316.208 | 0.761 | 1 |
| persistence | 2000 | gudhi | 1840.06 | 4.43 | 5.82 |
| persistence | 2000 | phat | 905.307 | 2.18 | 2.86 |
| persistence | 2000 | lophat | 2244.1 | 5.4 | 7.1 |
| alphaComplex | 10 | wasm | 0.0189213 | 1 | 1.54 |
| alphaComplex | 10 | geometry | 0.0122556 | 0.648 | 1 |
| alphaComplex | 10 | gudhi | 0.0620724 | 3.28 | 5.06 |
| alphaComplex | 300 | wasm | 2.37207 | 1 | 1.37 |
| alphaComplex | 300 | geometry | 1.72585 | 0.728 | 1 |
| alphaComplex | 300 | gudhi | excluded: output agreement failed; excluded from rankings | — | — |
| alphaComplex | 10000 | wasm | 93.1469 | 1 | 1.38 |
| alphaComplex | 10000 | geometry | 67.4968 | 0.725 | 1 |
| alphaComplex | 10000 | gudhi | excluded: output agreement failed; excluded from rankings | — | — |
| dcechComplex | 10 | wasm | 0.0167501 | 1 | 1.42 |
| dcechComplex | 10 | geometry | 0.0117814 | 0.703 | 1 |
| dcechComplex | 10 | gudhi | 0.0489972 | 2.93 | 4.16 |
| dcechComplex | 200 | wasm | 1.3481 | 1 | 1.35 |
| dcechComplex | 200 | geometry | 0.998724 | 0.741 | 1 |
| dcechComplex | 200 | gudhi | 5.17875 | 3.84 | 5.19 |
| dcechComplex | 2000 | wasm | 16.4605 | 1 | 1.33 |
| dcechComplex | 2000 | geometry | 12.3955 | 0.753 | 1 |
| dcechComplex | 2000 | gudhi | 61.1687 | 3.72 | 4.93 |
| witnessComplex | 10 | wasm | 0.00728229 | 1 | 1.77 |
| witnessComplex | 10 | geometry | 0.00411058 | 0.564 | 1 |
| witnessComplex | 10 | gudhi | 0.0149822 | 2.06 | 3.64 |
| witnessComplex | 300 | wasm | 0.445005 | 1 | 1.22 |
| witnessComplex | 300 | geometry | 0.363381 | 0.817 | 1 |
| witnessComplex | 300 | gudhi | 1.49333 | 3.36 | 4.11 |
| witnessComplex | 10000 | wasm | 18.005 | 1 | 1.19 |
| witnessComplex | 10000 | geometry | 15.0757 | 0.837 | 1 |
| witnessComplex | 10000 | gudhi | 72.1296 | 4.01 | 4.78 |
| cubicalT | 8 | wasm | 0.0122196 | 1 | 1.25 |
| cubicalT | 8 | native | 0.00973741 | 0.797 | 1 |
| cubicalT | 8 | gudhi | 0.0273852 | 2.24 | 2.81 |
| cubicalT | 8 | cripserT | 0.0341787 | 2.8 | 3.51 |
| cubicalT | 64 | wasm | 0.142901 | 1 | 1.54 |
| cubicalT | 64 | native | 0.0930695 | 0.651 | 1 |
| cubicalT | 64 | gudhi | 2.20391 | 15.4 | 23.7 |
| cubicalT | 64 | cripserT | 0.285893 | 2 | 3.07 |
| cubicalT | 1024 | wasm | 66.3621 | 1 | 1.42 |
| cubicalT | 1024 | native | 46.846 | 0.706 | 1 |
| cubicalT | 1024 | gudhi | 825.917 | 12.4 | 17.6 |
| cubicalT | 1024 | cripserT | 103.231 | 1.56 | 2.2 |
| cubicalV | 8 | wasm | 0.011782 | 1 | 1.2 |
| cubicalV | 8 | native | 0.00980695 | 0.832 | 1 |
| cubicalV | 8 | gudhi | 0.0128504 | 1.09 | 1.31 |
| cubicalV | 8 | cripserV | 0.0334403 | 2.84 | 3.41 |
| cubicalV | 64 | wasm | 0.145451 | 1 | 1.55 |
| cubicalV | 64 | native | 0.0938287 | 0.645 | 1 |
| cubicalV | 64 | gudhi | 1.62812 | 11.2 | 17.4 |
| cubicalV | 64 | cripserV | 0.272659 | 1.87 | 2.91 |
| cubicalV | 1024 | wasm | 66.178 | 1 | 1.37 |
| cubicalV | 1024 | native | 48.3766 | 0.731 | 1 |
| cubicalV | 1024 | gudhi | 637.742 | 9.64 | 13.2 |
| cubicalV | 1024 | cripserV | 105.235 | 1.59 | 2.18 |
| cubical3 | 4 | wasm | 0.0130156 | 1 | 1.22 |
| cubical3 | 4 | native | 0.0106984 | 0.822 | 1 |
| cubical3 | 4 | gudhi | 0.0856912 | 6.58 | 8.01 |
| cubical3 | 4 | cripserT | 0.0134112 | 1.03 | 1.25 |
| cubical3 | 16 | wasm | 0.48478 | 1 | 1.36 |
| cubical3 | 16 | native | 0.356589 | 0.736 | 1 |
| cubical3 | 16 | gudhi | 6.33719 | 13.1 | 17.8 |
| cubical3 | 16 | cripserT | 0.927758 | 1.91 | 2.6 |
| cubical3 | 128 | wasm | 615.999 | 1 | 1.36 |
| cubical3 | 128 | native | 452.694 | 0.735 | 1 |
| cubical3 | 128 | gudhi | 5329.26 | 8.65 | 11.8 |
| cubical3 | 128 | cripserT | 1091.48 | 1.77 | 2.41 |
| bottleneck | 10 | wasm | 0.00291784 | 1 | 2.26 |
| bottleneck | 10 | native | 0.00129312 | 0.443 | 1 |
| bottleneck | 10 | gudhi | 0.0419699 | 14.4 | 32.5 |
| bottleneck | 10 | hera | 0.206572 | 70.8 | 160 |
| bottleneck | 10 | julia | 0.0368493 | 12.6 | 28.5 |
| wasserstein | 10 | wasm | 0.00444312 | 1 | 1.32 |
| wasserstein | 10 | native | 0.00337732 | 0.76 | 1 |
| wasserstein | 10 | hera | 0.224399 | 50.5 | 66.4 |
| wasserstein | 10 | julia | 0.0143744 | 3.24 | 4.26 |
| bottleneck | 200 | wasm | 0.0407406 | 1 | 2.12 |
| bottleneck | 200 | native | 0.0191917 | 0.471 | 1 |
| bottleneck | 200 | gudhi | 3.7271 | 91.5 | 194 |
| bottleneck | 200 | hera | 6.05151 | 149 | 315 |
| bottleneck | 200 | julia | 13.3171 | 327 | 694 |
| wasserstein | 200 | wasm | 0.375327 | 1 | 1.22 |
| wasserstein | 200 | native | 0.306632 | 0.817 | 1 |
| wasserstein | 200 | hera | 21.3907 | 57 | 69.8 |
| wasserstein | 200 | julia | 91.6055 | 244 | 299 |
| bottleneck | 2000 | wasm | 1.58339 | 1 | 1.71 |
| bottleneck | 2000 | native | 0.925523 | 0.585 | 1 |
| bottleneck | 2000 | gudhi | 336.208 | 212 | 363 |
| bottleneck | 2000 | hera | 223.31 | 141 | 241 |
| bottleneck | 2000 | julia | 2825.12 | 1.78e+03 | 3.05e+03 |
| wasserstein | 2000 | wasm | 77.1659 | 1 | 1.13 |
| wasserstein | 2000 | native | 68.5554 | 0.888 | 1 |
| wasserstein | 2000 | hera | 716.817 | 9.29 | 10.5 |
| wasserstein | 2000 | julia | excluded: worker exceeded call budget | — | — |

Ratios = comparator / ours. Above one favors Topolab. Native and wasm are distinct columns.

Build: `be2d4bc8c67f5b1f28ab340d65380a0783ecbec9`. Machine: Apple M2 Ultra, macOS-26.6.2-arm64-arm-64bit.

| Function | Size | wasm/native | Start load | Gate wait (s) | Overloaded |
|---|---:|---:|---:|---:|---|
| zigzag | 15 | 1.67 | 3.80 | 0.0 | False |
| zigzag | 100 | 2.78 | 4.06 | 0.0 | False |
| zigzag | 400 | 2.11 | 4.06 | 0.0 | False |
| rips | 10 | 1.65 | 2.83 | 0.0 | False |
| ripsComplex | 10 | 1.17 | 3.74 | 0.0 | False |
| rips | 200 | 1.31 | 2.63 | 0.0 | False |
| ripsComplex | 200 | 1.01 | 5.04 | 0.0 | False |
| rips | 2000 | 1.23 | 2.53 | 0.0 | False |
| ripsComplex | 2000 | 0.833 | 5.80 | 0.0 | False |
| persistence | 10 | 1.21 | 2.94 | 0.0 | False |
| persistence | 200 | 1.35 | 2.94 | 0.0 | False |
| persistence | 2000 | 1.31 | 2.94 | 0.0 | False |
| alphaComplex | 10 | 1.54 | 3.17 | 0.0 | False |
| alphaComplex | 300 | 1.37 | 3.00 | 0.0 | False |
| alphaComplex | 10000 | 1.38 | 3.00 | 0.0 | False |
| dcechComplex | 10 | 1.42 | 2.85 | 0.0 | False |
| dcechComplex | 200 | 1.35 | 2.94 | 0.0 | False |
| dcechComplex | 2000 | 1.33 | 2.94 | 0.1 | False |
| witnessComplex | 10 | 1.77 | 2.94 | 0.0 | False |
| witnessComplex | 300 | 1.22 | 2.94 | 0.0 | False |
| witnessComplex | 10000 | 1.19 | 2.94 | 0.0 | False |
| cubicalT | 8 | 1.25 | 4.87 | 0.0 | False |
| cubicalT | 64 | 1.54 | 4.87 | 0.0 | False |
| cubicalT | 1024 | 1.42 | 4.72 | 0.0 | False |
| cubicalV | 8 | 1.2 | 4.29 | 0.0 | False |
| cubicalV | 64 | 1.55 | 4.26 | 0.0 | False |
| cubicalV | 1024 | 1.37 | 4.26 | 0.0 | False |
| cubical3 | 4 | 1.22 | 5.12 | 0.0 | False |
| cubical3 | 16 | 1.36 | 5.12 | 0.0 | False |
| cubical3 | 128 | 1.36 | 5.12 | 0.0 | False |
| bottleneck | 10 | 2.26 | 2.94 | 0.0 | False |
| wasserstein | 10 | 1.32 | 3.11 | 0.0 | False |
| bottleneck | 200 | 2.12 | 3.34 | 0.0 | False |
| wasserstein | 200 | 1.22 | 3.47 | 0.0 | False |
| bottleneck | 2000 | 1.71 | 3.28 | 0.0 | False |
| wasserstein | 2000 | 1.13 | 3.63 | 0.0 | False |

Checked losses against wasm: zigzag n=15: dionysus (0.89×); persistence n=10: phat (0.386×).

See [README](README.md) for input scope, tolerances, timer boundaries, thread limitations and excluded exports. Causes of speed differences are unexplained. This is a sampled single-machine experiment, not a blanket package ranking.
