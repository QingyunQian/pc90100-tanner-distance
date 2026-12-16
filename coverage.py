"""Small independent checks of the combinatorial part of the PC-90100 cover."""
from itertools import combinations, combinations_with_replacement
from math import comb


def supported(sector, degrees):
    s = len(degrees)
    if s <= 4:
        return True
    if sector == "X":
        return s in (5, 6) and max(degrees[:-3]) == 4
    if s == 5:
        return max(degrees[:2]) <= 5
    if s == 6:
        return max(degrees[:4]) <= 5 and sum(degrees[2:4]) <= 8
    if s == 7:
        return degrees[3] == 3 and degrees[4] <= 4
    return s == 8 and all(w == 3 for w in degrees)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for size in range(4, 9):
        masks = [sum(1 << v for v in t) for t in combinations(range(12), size)]
        reps = {min(m, (m >> 6) | ((m & 63) << 6)) for m in masks}
        fixed = comb(6, size//2) if size % 2 == 0 else 0
        assert len(masks) == comb(12, size) and 2*len(reps) == len(masks)+fixed
        print("target size", size, "subsets", len(masks), "representatives", len(reps))
    for kind, low, step in [("X", 4, 2), ("Z", 3, 1)]:
        for s in range(5, 24//low+1):
            max_degree = 24 - low*(s-1)
            valid = [d for d in combinations_with_replacement(
                range(low, max_degree+1, step), s) if sum(d) <= 24]
            assert valid and all(supported(kind, d) for d in valid)
            print(kind, s, len(valid), "sorted degree patterns")
    for s, f, n1 in [(5, 3, 1), (6, 3, 1), (6, 2, 2), (8, 2, 3)]:
        # For sizes 5,6 any f source labels can be unrestricted. For size 8
        # the first two are unrestricted, regardless of the location of gaps.
        for support in combinations(range(12), s):
            for free in ([support[:2]] if s == 8 else combinations(support, f)):
                begin = max(free)+1 if s == 8 else 0
                assert begin <= 6
                available = [j for j in range(begin, 12) if j not in free]
                outside = [j for j in support if j not in free]
                gaps = len(available) - len(outside)
                assert set(outside[:n1]) <= set(available[:n1+gaps])
                assert set(outside[n1:]) <= set(available[n1:])
    print("All degree, symmetry-count and ordered split checks passed")


if __name__ == "__main__":
    main()
