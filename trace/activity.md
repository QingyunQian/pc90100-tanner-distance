# PC-90100 · Selected activity from the assisted solution

2026-12-16, UTC+08. Approximate times. This is a curated, redacted record of actions, commands and output excerpts. It omits account, network, machine and unrelated session information. The pilot programs were exploratory versions. Only the final verifier and its inputs are needed for reproduction.

## 13:21–13:24 · Public search

The public catalog and repository were checked for the 672-qubit case. Searching the repository for `"PC-90100"` identified [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1181). The problem calls for the overall distance, with expert review. The fixed Julia test and constructor are linked in [the README](../README.md).

## 13:32–13:35 · First supports

```text
$ python3 -I instance.py
rank HX HZ 288 380
row weights [12, 16]
```

The restricted kernel search at a fixed A index gave a best nontrivial weight of 29. A four-block diagnostic first used a cutoff of 26. The following excerpts include the recompiled small search with a wider threshold.

```text
Z 4 L 126225 19 126225 9042869 3508349 0

$ g++ -std=c++20 -mpopcnt -O3 small.cpp -o small
$ ./small
best 28 cost 0 free 805622289 68964677 3801088 73874
sets 39 2059
best 27 cost 0 free 5767168 100801784 411175260 720896
sets 456 480
```

A binary rank test on the weight-27 vector raised the Z rank to 381.

## 13:36–13:42 · Larger supports and input checks

The three-unrestricted-source pilots below were stopped early. They contribute no exclusion bound.

```sh
OMP_NUM_THREADS=12 ./pilot Z
OMP_NUM_THREADS=5 ./fast Z 7 L
```

An early permutation-audit edit produced `NameError: name 'S' is not defined`. The obsolete definition was removed. The revised check used seven-symbol permutations and compared the two check row spaces. The final audit additionally verifies the weight-25 support.

The two-unrestricted-source diagnostic at target size six completed in both orientations. Its thresholds differed from those of the proof.

```text
$ OMP_NUM_THREADS=10 ./fast Z 6
sector size src systems max_dim matches assignments trivial logical_le26 hits27
Z 6 L 31152 6 2109054910 8967752480 8878925628 18 228
Z 6 R 31152 4 2413030882 8082063458 8006623132 144 60

$ OMP_NUM_THREADS=11 ./loc Z 6 L
HIT 25 1206 3 67719 34144270 : 425 473 485 426 474 486 440 452 464 500 429 477 489
```

Decoding the two unrestricted masks and appending the outside edges gave the support in [Z.txt](../Z.txt). The two machines agreed on the weight, syndrome and augmented rank.

## 13:43–13:46 · Final exclusion

```sh
python3 -I instance.py
python3 -B audit.py
python3 -B coverage.py
g++ -O3 -std=c++20 -mpopcnt -fopenmp -Wall -Wextra verify.cpp -o verify
OMP_NUM_THREADS=14 ./verify
```

The other CPU host used seven threads and also enabled `-D_GLIBCXX_ASSERTIONS`. Selected output follows.

```text
Z witness weight 25, HX syndrome zero, HZ rank 380 -> 381
All degree, symmetry-count and ordered split checks passed
Z 6 L 31152 6 964053143 4195845526 4156927603 0 11
Z 6 R 31152 4 1048921239 3483317079 3448194743 0 71
PASS, no logical of weight at most 24 in either sector
```

The two runs gave identical [complete output](../check_output.txt), SHA-256 `227448f99cbaa9cc4a7ee78d50dcceda0c531e0caec1be57987aa63b11db311f`. The positive controls at weight 25 belong to an overlapping set of branches.
