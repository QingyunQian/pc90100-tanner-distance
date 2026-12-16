# PC-90100 · Exact distance of the 672-qubit lifted quantum Tanner code

**The specified [[672,4]] code has dZ = 25, dX ≥ 26 and d = 25.** The weight-25 Z logical improves the reported upper bound of 28. The exhaustive computation excludes every weight through 24 in both sectors. Even parity in the X search gives the additional step to 26. The exact separate value of dX remains open here.

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Proof and coverage](proof.md) · [Witness](Z.txt) · [Verification output](check_output.txt) · [Log](log.md) · [Redacted activity](trace/activity.md)

The code uses the noncommuting group SmallGroup(12,1), case 3. Physical qubits are edges between local syndrome blocks. A zero-syndrome vector of weight at most 24 can occupy at most six blocks per side in the X search or eight per side in the Z search. A central involution reduces the number of target sets. Enumerating short words on the lightest source blocks allows the remaining choices to be solved by binary elimination.

## Quick check

Use Python 3.10 or newer with assertions enabled. No external Python packages are needed. Run in a clean checkout.

```sh
set -e
python3 -I instance.py
python3 -B audit.py
python3 -B coverage.py
```

The first command creates `graph.txt`. The second checks two constructions of the matrices, orthogonality, the four logical tests and the weight-25 support by independent elimination. The third checks the combinatorial bounds. The short check certifies the upper bound. The full lower-bound proof also requires the enumeration below.

## Full verification

GCC with C++20, OpenMP and unsigned 128-bit integers was used. The following command targets x86-64 CPUs with POPCNT. Other supported CPU targets can omit `-mpopcnt`. The thread count is adjustable. The counters are deterministic.

```sh
set -e
g++ -O3 -std=c++20 -mpopcnt -fopenmp -Wall -Wextra verify.cpp -o verify
(
    set -e
    python3 -I instance.py
    python3 -B audit.py
    python3 -B coverage.py
    OMP_NUM_THREADS=8 ./verify
) > reproduced.txt
diff -u check_output.txt reproduced.txt
```

The last line should report no logical through weight 24 in either sector. Each row counts a family of branches with possible repetitions. The column `trivial` counts assignments in affine spaces whose logical tags vanish identically. The final column is a positive control at weight 25. See Sections 3–5 of [the proof](proof.md) for the scope of the counts. Physics Commons specifies expert review for this problem. The verifier supplied here is part of the solution.

## Optional audit of the fixed input

After the quick check, the following verifies digests of both pinned files and compares the local data and literal permutations.

```sh
set -e
source_root=https://raw.githubusercontent.com/QuantumSavory/QuantumExpanders.jl/71058f87fc91c0d1f16e8932769a990b3e5609ef
curl -fsSL "$source_root/test/test_lifted_quantum_tanner_table2.jl" -o cases.jl
curl -fsSL "$source_root/src/lifted_quantum_tanner.jl" -o constructor.jl
python3 -B audit.py cases.jl constructor.jl
```

Both implementations reproduce the Julia formulas in Python. They use the group ordering in Section 1 of the proof and require no Julia runtime.

## Sources and credit

- [PC-90100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90100) and [proposal #1181](https://github.com/OpenRSI-Foundation/physics-commons/issues/1181). The proposer is also the solver.
- [Mian et al., Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/pdf/2608.12509), Tables 3, 10 and 11.
- [Fixed generator, case 3](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L128-L154), [constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl) and [OSCAR convention](https://docs.oscar-system.org/v1.4/Groups/permgroup/).
- Earlier implementations for [PC-90103](https://github.com/OpenRSI-Foundation/physics-commons/issues/1316) and [PC-90104](https://github.com/OpenRSI-Foundation/physics-commons/issues/1317) by the same contributor. This case has a different group, a new witness and different branch coverage.

OpenAI Codex (GPT-6) assisted with research, proof design, implementation, testing and writing. Text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
