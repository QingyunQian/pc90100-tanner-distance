# PC-90100 research log

Qingyun Qian · 2026-12-16 · Approximate times in UTC+08

## 13:21–13:24 · Selection and scope

I checked the public problem and contribution lists and searched the Physics Commons issues for PC-90100. I found [my original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1181) and no earlier posted solution for this case. The reported Z upper estimate was 28. I chose this question because the graph method in my [PC-90104 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/1317) could be adapted to the noncommuting group. There is no official machine checker.

## 13:32–13:35 · Constructing the instance

I represented the 12 elements by powers of a three-cycle followed by powers of an order-four generator. Binary ranks were 288 and 380. Testing the kernel at one fixed A index produced a minimum nontrivial word of weight 29 in those restricted tests. Searching four occupied vertices per side already produced a Z word of weight 27. An initial small-case run used an older threshold of 26 from a previous test. Raising the diagnostic threshold to 28 exposed the new word.

The small search used the order-two central translation, since a general group translation need not commute with the A and B actions. The later audit checked every product using permutations on seven symbols. An early edit of the permutation audit left a stale group definition, which raised a name error. I removed the obsolete definition and checked the pinned files and both row spaces.

## 13:36–13:43 · A shorter word and a tighter cover

An exploratory three-free-source Z search was slow at target size six. A similar seven-target pilot also ran slowly. I stopped these incomplete trials. A two-free-source variant with four short words in two pairs completed size six and reported positive hits below 27. A diagnostic version recorded the edge indices as well as the two unrestricted masks. Direct elimination on the recovered supports established weight 25, X syndrome zero and a Z stabilizer rank increment from 380 to 381. The selected word is in [Z.txt](Z.txt).

I tightened the lower-bound target to 24. This makes every occupied degree three at eight sources, allowing the first two used labels to be chosen as unrestricted sources. Seven sources require four degree-three vertices. Six sources permit any pairing of the four lightest. The sorted degree cases and order windows were separately checked. The first diagnostic runs with wider covers were only used for exploration.

## 13:43–13:46 · Complete verification

The final C++ enumeration ran on two CPU hosts using 7 and 14 OpenMP threads. The 7-thread build also enabled C++ library assertions. All 14 summary rows and both complete output files agreed byte for byte. The verifier found zero logicals through weight 24 and 82 weight-25 occurrences in its overlapping cover. The minimum is therefore 25. The separate X lower bound of 26 uses parity.

The two runs reproduce the same enumeration. Independent input and witness checks use explicit permutation matrices and a separate binary elimination. The [README](README.md) supplies the commands. The [activity excerpts](trace/activity.md) record exploratory results. The [complete verification output](check_output.txt) includes the final counters.
