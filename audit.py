"""PC-90100 independent row construction, logical witness and data audit."""
import ast
import hashlib
import re
import sys
from itertools import product
from pathlib import Path

import instance


def perm(*cycles):
    out = list(range(1,8))
    for cycle in cycles:
        for i,j in zip(cycle,cycle[1:]+cycle[:1]):
            out[i-1] = j
    return tuple(out)


def mul(x,y):
    return tuple(y[i-1] for i in x)


def inv(x):
    return tuple(x.index(i)+1 for i in range(1,8))


I = perm()
R = perm((5,6,7))
T = perm((1,4,3,2),(6,7))
U = perm((1,4,3,2),(5,7))
V = perm((1,4,3,2),(5,6))
GROUP = [mul(a,b) for b in (I,T,mul(T,T),inv(T)) for a in (I,R,inv(R))]
A = [I,I,R,R,T,U,V,inv(T)]
B = [I,I,R,R,T,T,U]
P = [1,2,3,5,6,7,4]
HA = ["10000111","01001011","00101101","00011110"]
GA = ["01111000","10110100","11010010","11100001"]
GB = ["1011100","1110010","0111001"]


def eliminate(rows):
    pivots = {}
    for v in rows:
        while v:
            k = v.bit_length()-1
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return pivots


def dual():
    # Find a basis for ker(G_B) by testing all 7-bit vectors.
    vectors = [x for x in range(1,128)
               if all((int(w,2)&x).bit_count()%2==0 for w in GB)]
    basis = eliminate(vectors)
    assert len(vectors)==15 and len(basis)==4
    return [f"{x:07b}" for x in basis.values()]


def construct():
    hx, hz = [], []
    hb = dual()
    for layer in (0,1):
        for a,b in product(HA,GB):
            for g in GROUP:
                row = 0
                for i,j in product(range(8),range(7)):
                    if a[i]=="1" and b[P[j]-1 if layer else j]=="1":
                        col = mul(mul(A[i],g),inv(B[j])) if layer else g
                        row |= 1 << ((7*i+j)*12+GROUP.index(col))
                hx.append(row)
        for a,b in product(GA,hb):
            for g in GROUP:
                row = 0
                for i,j in product(range(8),range(7)):
                    if a[i]=="1" and b[j if layer else P[j]-1]=="1":
                        col = mul(A[i],g) if layer else mul(g,inv(B[j]))
                        row |= 1 << ((7*i+j)*12+GROUP.index(col))
                hz.append(row)
    return hx,hz


def source_audit(cases,constructor):
    src = Path(cases).read_bytes()
    assert hashlib.sha256(src).hexdigest()=="987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be"
    assert hashlib.sha256(Path(constructor).read_bytes()).hexdigest()=="e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b"
    src = src.decode("utf-8")
    for name,data in [("H844",HA),("G844",GA),("G734",GB)]:
        s = src.split(name+" = [",1)[1].split("]",1)[0]
        assert ["".join(row.split()) for row in s.strip().split(";")]==data
    assert "H734 = dual_code(G734)" in src
    case = src.split("cases = [",1)[1].split("dx = ",3)[2]
    assert "group = (12, 1)" in case and "p1 = 1:8" in case
    assert "ca = :c844" in case and "cb = :c734" in case
    for name,data in [("A",A),("B",B)]:
        s = re.search(r"\b"+name+r" = (\[.*?\])",case,re.S).group(1)
        assert [perm(*cycles) for cycles in ast.literal_eval(s)]==data
    assert ast.literal_eval(re.search(r"p2 = (\[.*?\])",case).group(1))==P
    print("Pinned source digests and case 3 inputs OK")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    if len(sys.argv)>1:
        source_audit(*sys.argv[1:])
    assert len(set(GROUP))==12
    assert all(GROUP[instance.mul(i,j)]==mul(x,y)
               for i,x in enumerate(GROUP) for j,y in enumerate(GROUP))
    assert [GROUP[i] for i in instance.A]==A and [GROUP[i] for i in instance.B]==B
    assert GROUP[6]!=I and all(mul(GROUP[6],g)==mul(g,GROUP[6]) for g in GROUP)
    print("Group law, generating lists and central translation OK")
    hx,hz = construct()
    raw = Path("graph.txt").read_text(encoding="ascii").splitlines()
    assert len(raw)==1344
    for h,b,offset,rank,stabs in [(hx,12,672,288,hz),(hz,16,0,380,hx)]:
        edges = [list(map(int,line.split())) for line in raw[offset:offset+672]]
        assert all(len(x)==5 for x in edges)
        other = instance.rows([x[:4] for x in edges],b)
        tags = [sum(((e[4]>>j)&1)<<i for i,e in enumerate(edges)) for j in range(4)]
        assert len(eliminate(other))==len(eliminate(h))==len(eliminate(h+other))==rank
        assert len(eliminate(h+tags))==rank+4
        assert all((s&v).bit_count()%2==0 for s in stabs for v in h+tags)
        print("Row-space equality, rank",rank,"with logical tests",rank+4)
    support = list(map(int,Path("Z.txt").read_text(encoding="ascii").split()))
    assert len(support)==len(set(support))==25 and min(support)>=0 and max(support)<672
    w = sum(1<<i for i in support)
    assert all((r&w).bit_count()%2==0 for r in hx)
    assert len(eliminate(hz+[w]))==381
    print("Z witness weight 25, HX syndrome zero, HZ rank 380 -> 381")


if __name__=="__main__":
    main()
