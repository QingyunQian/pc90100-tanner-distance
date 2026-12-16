# Exact distance of the 672-qubit lifted Tanner code in PC-90100

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Theorem.** The code in [Physics Commons PC-90100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90100) has
$$
d_Z=25,\qquad d_X\ge 26,\qquad d=25.
$$
We count physical qubits with ideal syndrome measurement. The exact separate value of $d_X$ is left open. The proof combines a short explicit witness with a deterministic finite exclusion over $\mathbb F_2$.

## 1. Matching the specified instance

[Mian et al., Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/pdf/2608.12509), Table 3, report estimates $d_X\le48$ and $d_Z\le28$ for this entry. We use the [third case in the fixed Julia generator](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L128-L154). The first permutation is the identity. The second, $P$, has one-based image list $(1,2,3,5,6,7,4)$. It permutes columns of both local B matrices as in the [constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L330-L340).

**Group order.** Use [OSCAR's permutation convention](https://docs.oscar-system.org/v1.4/Groups/permgroup/), so $(xy)(i)=y(x(i))$. Let $r=(5\,6\,7)$ and $t=(1\,4\,3\,2)(6\,7)$. Write elements as $r^at^b$ with index $3b+a$, $0\le a<3$ and $0\le b<4$. Since $trt^{-1}=r^{-1}$, multiplication in pair coordinates is
$$
(a,b)(c,e)=(a+(-1)^bc\bmod3,\ b+e\bmod4).
$$
The lists from the generator, including multiplicities, are
$$
A=(0,0,1,1,3,4,5,9),\qquad B=(0,0,1,1,3,3,4).
$$
In particular $rt=(1\,4\,3\,2)(5\,7)$ and $r^2t=(1\,4\,3\,2)(5\,6)$. For zero-based indices $0\le i<8$, $0\le j<7$, the qubit $(i,j,g)$ has index
$$q=84i+12j+\operatorname{index}(g).$$
Using a different iteration order for group elements permutes check rows and qubits. The coordinate map follows the same triple in that order.

**Checks.** Write $H_A,G_A,G_B$ for the [fixed local matrices](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L32-L51). Write $G_B=[M\mid I_3]$ and take $H_B=[I_4\mid M^T]$. This spans the required dual. Changing the dual basis acts by invertible row operations in each block and preserves both the kernel and the row space. The first local row occupies the least significant bit in [instance.py](instance.py).

For a local block at vertex $u$, the left and right [permutation matrices](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L70) select columns $A_i u$ and $uB_j^{-1}$. Inverting these maps gives the vertices of the two [block rows](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L145-L160) that meet qubit $(i,j,g)$. Subscripts below denote columns, with $P$ converted to zero-based indexing.

| Matrix | Left vertex | Left column | Right vertex | Right column |
|---|---|---|---|---|
| $H_X$ | $g$ | $H_{A,i}\otimes G_{B,j}$ | $A_i^{-1}gB_j$ | $H_{A,i}\otimes G_{B,P(j)}$ |
| $H_Z$ | $gB_j$ | $G_{A,i}\otimes H_{B,P(j)}$ | $A_i^{-1}g$ | $G_{A,i}\otimes H_{B,j}$ |

The order of factors matters. [audit.py](audit.py) separately constructs rows by applying the translations to literal permutations on seven symbols, enumerates a basis for $\ker G_B$, and checks all 144 products and both lists. It verifies equality of each pair of row spaces by stacking them and computing ranks. The matrices have ranks 288 and 380, satisfy $H_XH_Z^T=0$, and encode $672-288-380=4$ qubits. The audit can also check the input files against the pinned digests.

## 2. A weight-25 Z logical

The following [zero-based support](Z.txt) defines a binary vector $w$.

~~~text
13 24 25 36 37 72 180 241 264 325 425 426 429
432 440 452 464 473 474 477 485 486 489 493 500
~~~

There are 25 distinct qubits. Direct binary elimination in [audit.py](audit.py) verifies
$$
H_X w^T=0,\qquad \operatorname{rank}\begin{pmatrix}H_Z\\w\end{pmatrix}=381>380.
$$
Thus $d_Z\le25$. In the graph of $H_X$ its occupied left vertices are $0,1,5,6,8,9$ with degrees $6,6,3,3,4,3$. The occupied right vertices are $1,2,4,5,7,10$ with degrees $3,6,6,3,4,3$. This independently checkable upper bound improves the reported value of 28.

## 3. Covering all weights through 24

For the X search, let $H=H_Z$ and $S=H_X$. Interchange them for Z. We seek $v$ with $Hv^T=0$ and $v\notin\operatorname{row}S$. Regard every qubit as a distinct edge of the two-sided graph for $H$, retaining parallel edges.

At each vertex the 56 incident edges have distinct nonzero local columns. Indeed each pair of factor columns occurs once by bijectivity of the translations. The factors within each list are nonzero and distinct. Over $\mathbb F_2$ the two factors of a nonzero simple tensor are unique. Consequently every occupied vertex has degree at least three. In the X search all columns of $G_A$ and $H_B$ have odd weight in the chosen basis. Summing the local equations forces every occupied degree even, hence at least four. The weight of any vector in $\ker H_Z$ is therefore even as well.

Each side has degree sum $|v|$. Let $s$ be the larger number of occupied vertices on either side. For $|v|\le24$ one has $s\le6$ for X and $s\le8$ for Z. When $s\le4$, pad both sides to four vertices and solve the full restricted problem. Otherwise choose a side with $s$ occupied vertices as source and pad the target set to $s$. Both orientations are included.

Allow all edges from $f$ unrestricted sources into the padded target set. On the other $s-f$ occupied sources use nonempty local words of zero source syndrome. The following table gives upper bounds on the weight of each outside word and the total weights of two disjoint groups of outside words.

| Sector | $s$ | $f$ | Per-word cap | Group sizes | Group weight caps |
|---|---:|---:|---:|---|---|
| Both | ≤4 | 4 | none | none | none |
| X | 5 | 3 | 4 | 1 and 1 | 4 and 4 |
| X | 6 | 3 | 4 | 1 and 2 | 4 and 8 |
| Z | 5 | 3 | 5 | 1 and 1 | 5 and 5 |
| Z | 6 | 2 | 5 | 2 and 2 | 8 and 8 |
| Z | 7 | 2 | 4 | 2 and 3 | 7 and 9 |
| Z | 8 | 2 | 3 | 3 and 3 | 9 and 9 |

**Proof of the caps.** Sort the occupied source degrees as $d_1\le\cdots\le d_s$. Unless specified otherwise, take the $f$ largest degrees as the unrestricted sources. Ties can be broken arbitrarily.

- X with five sources has $d_2=4$ since $d_2\ge6$ costs $4+4\cdot6=28$ or more. With six sources all degrees are four.
- Z with five sources has $d_2\le5$ since $3+4\cdot6>24$.
- Z with six sources has $d_4\le5$ since $3\cdot3+3\cdot6>24$. If $d_4=5$, the first three degrees must all be three. Thus even the two largest outside degrees have sum at most eight. Every split into pairs works.
- Z with seven sources has $d_4=3$ and $d_5\le4$. Otherwise the weight is at least $3\cdot3+4\cdot4=25$ or $4\cdot3+3\cdot5=27$, respectively. Group three degree-three words together. The remaining two have sum at most seven. The verifier considers all disjoint pairs and triples meeting the caps.
- Z with eight sources has all degrees three. The two lowest **vertex labels** in the support can be taken unrestricted. They must lie in labels 0 through 5 because at most four vertices are absent. Every other used source has a label strictly larger than the second chosen one.

**Ordering.** Except for Z with seven sources, the group sizes can be filled in increasing order of vertex label. Form the increasing list of possible outside sources by omitting the unrestricted ones, also excluding the prefix through the second chosen label for size eight. If $u$ of the remaining positions are unused and the group sizes are $n_1,n_2$, the first group lies in the first $n_1+u$ positions. The second lies after position $n_1$ in one-based indexing. These windows suffice even if they also admit additional splits.

**Symmetry.** The order-two element $t^2$ is central. Multiplication by it sends index $j$ to $(j+6)\bmod12$. Replacing $g$ throughout by $gt^2$ permutes the blocks of both check matrices by this same involution, preserving the CSS quotient and physical weight. Thus we may choose the smaller target mask of each such pair, translating the sources along with it. No other group translation is required. After translation, the unrestricted sources and the ordered split can be selected again using the rules above. The number of representatives at target size $s$ is
$$
\frac{\binom{12}s+F_s}{2},\qquad F_s=\begin{cases}\binom6{s/2}&s\ \mathrm{even},\\0&s\ \mathrm{odd}.\end{cases}
$$
Here fixed sets are unions of two-cycles. The counts are 255, 396, 472, 396 and 255 at sizes 4 through 8. [coverage.py](coverage.py) checks these counts, all sorted small degree patterns and all positional windows. The C++ program separately checks the permutation of the actual columns.

## 4. Exact search in a branch

[verify.cpp](verify.cpp) processes a branch specified by a sector, an orientation, a padded target mask and a set of unrestricted sources. It uses the following linear maps.

**Testing all four encoded qubits.** The four extra rows constructed by [instance.py](instance.py) extend a basis of $\operatorname{row}H$ to a basis of $(\operatorname{row}S)^\perp$. This is checked independently by rank and orthogonality in [audit.py](audit.py). Store the four pairings with an edge as its four-bit tag. For any $v\in\ker H$, its tag is zero exactly when $v$ annihilates the full extended basis, equivalently when $v\in\operatorname{row}S$. This tests arbitrary sums of logical representatives. Tags add by XOR.

**Unrestricted sources.** Restrict the edges to the selected target mask. At each unrestricted source, eliminate the local syndrome columns. Record the combination of physical edges, target syndrome and tag of each dependency. The dependencies form a basis of the local kernel, since each has a new nonpivot column and otherwise uses only earlier columns. Distinct sources have disjoint sets of edges. Their bases thus form a basis for all unrestricted words satisfying the source equations. Next eliminate these basis vectors using their target syndromes. The new dependencies form a basis of the homogeneous solution space for the unrestricted edges satisfying both sides.

**Outside words.** At an outside source enumerate all subsets of distinct allowed incident edges up to the cap in Section 3 and retain the nonempty ones with zero local syndrome. Reduce each of their target syndromes by the fixed second pivot table, keeping track of the resulting unrestricted masks and tag changes. This reduction is a linear map. Therefore a pair of disjoint groups admits a completion precisely when its two residual syndromes agree. In that case their XOR is zero and the XOR of their recorded unrestricted masks gives one completion. The hash table is only an index. Every entry in a bucket is retained, disjointness is tested explicitly, and equality is checked on the full residues. The small case without outside words starts from the zero completion.

**All completions.** For a compatible branch with nullity $k$, add to the particular completion every subset sum of the $k$ homogeneous dependencies. If the particular tag and all dependency tags are zero, every completion is a stabilizer. The program counts that entire affine space in the column marked “trivial” without testing individual weights. Otherwise it runs through $2^k$ combinations in binary reflected Gray order, starting with the empty subset and toggling the dependency at the least significant set bit on step $i=1,\ldots,2^k-1$. For a nonzero tag the physical weight equals the total outside cost plus the population counts of the free masks, since the source sets are disjoint.

At most 96 target syndrome bits are used ($6\cdot16$ or $8\cdot12$). One 64-bit mask per free source suffices for its 56 incident edges. Each thread uses its own pivot tables, groups, hash buckets and counters. Reductions only add counts or take maxima. The program checks mask capacities, counter capacity, local columns, central symmetry and the number of systems visited.

## 5. Counts and conclusion

The [verification output](check_output.txt) covers 930,836 linear systems, 5,578,164,264 compatible outside selections and 35,048,031,733 assignments with branch multiplicity. Of the assignments, 31,291,695,530 are in spaces with identically zero tag. The largest homogeneous nullity is 19. There are **no nonzero-tag words through weight 24** in either sector. The size-six Z branches also detect 82 weight-25 occurrences. This positive control is not a count of distinct minimum words. Branches can overlap and the proof of coverage ends at 24.

The lower bound therefore gives $d_Z\ge25$ and, by the even-degree argument, $d_X\ge26$. The explicit Z witness proves $d_Z\le25$. Thus $d_Z=d=25$. $\square$

[Reproduction instructions](README.md) · [Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1181) · [Discovery log](log.md)
