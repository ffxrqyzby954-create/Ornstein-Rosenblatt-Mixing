"""Finite checks for the block construction. Run with Python 3, without -O.

Exhaustive checks use a binary toy chain of order two. The very large
parameters in the paper are used only for the separate scale estimates.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Please run without -O.")

def words(length):
    return product((0, 1), repeat=length)

def chain_weight(y):
    # For each step use translation a_c = 1-c and list [0,0,1].
    return prod(2 if y[i+2] == (y[i] ^ (1-y[i+1])) else 1
                for i in range(len(y)-2))

def norm_check():
    states = list(words(2))
    p = [[F(chain_weight(x + (z[1],)), 3) if z[0] == x[1] else F(0)
          for z in states] for x in states]
    assert all(sum(row) == 1 for row in p)
    assert all(sum(col) == 1 for col in zip(*p))
    centered = [[sum(p[i][a]*p[a][j] for a in range(4))-F(1,4)
                 for j in range(4)] for i in range(4)]
    hs2 = sum(x*x for row in centered for x in row)
    assert hs2 <= F(2,3)**2
    print("Squared Hilbert-Schmidt bound for the centered two-step matrix:", hs2)

def disintegration_check():
    left, right = {}, {}
    alternatives = 0
    for k in range(1, 8):
        by_child = [Counter() for _ in range(k)]
        by_side = [[Counter(), Counter()] for _ in range(k)]
        mass = 0
        for data in words(2*k):
            uv = tuple(zip(data[::2], data[1::2]))
            y = tuple(uv[t][1] ^ uv[t+1][0] for t in range(k-1))
            # Each child is uniform on the left, with flip probability 1/3.
            w = prod(2 if u == v else 1 for u, v in uv) * chain_weight(y)
            for padding in words(max(0, 2-len(y))):
                a, b = (y+padding)[:2], (padding+y)[-2:]
                mass += w
                alternatives += 1
                for z, (u, v) in enumerate(uv):
                    by_child[z][(u,v,y)] += w
                    by_side[z][0][(uv[:z],u,a)] += w
                    by_side[z][1][(uv[z+1:],v,b)] += w
        denom = 2**min(2, k-1) * 3**max(0, k-3)
        for z in range(k):
            for u, v in words(2):
                for y in words(k-1):
                    assert by_child[z][u,v,y]*6*denom == (
                        (2 if u == v else 1)*chain_weight(y)*mass)
            for obs, memory, width in [(by_side[z][0],left,z),
                                      (by_side[z][1],right,k-z-1)]:
                law = {key:F(value,mass) for key,value in obs.items()}
                assert law == memory.setdefault(width, law)
    print("Weighted configurations checked, including shared padding:", alternatives)
    print("One-sided marginals agree across all opposite widths tested.")

def context_check():
    # With disjoint contexts, count successful translation tables exactly.
    # Here r=3, and the list of increments consists of just zero.
    table = list(words(4))
    def constraints(y):
        return [(2*y[i+1]+y[i+2], y[i+3]^y[i])
                for i in range(len(y)-3)]
    count = 0
    pairs = [constraints(w) for length in (4,5,6) for w in words(length)]
    for first in pairs:
        for second in pairs:
            rules = first+second
            if len(set(c for c, _ in rules)) != len(rules):
                continue
            valid = sum(all(a[c] == v for c, v in rules) for a in table)
            assert valid*2**len(rules) == len(table)
            count += 1
    print("Independent-context pairs checked:", count)

def scale_check():
    # Illustrative scale inequalities, not an enumeration of the alphabet.
    M, h0, r = 2**60, 2**512, 32
    L = 10*r
    for j in range(1,1001):
        h = h0*r**(j-1)
        K = (M*2**j)**2
        d = 4*(h+1)*4**j
        logd = d.bit_length()
        logK = K.bit_length()
        logDprev = 0 if j == 1 else 1+logK+(K//4)*logd
        assert 1+2*logK+2*K*logd+h <= r*h//4
        assert (2+2*L)*logK+2*K*(logDprev+logd)+(2+2*r)*h+2 < 3*L*h//4
        assert 60+j+2*logK+2 < (r-1)*h
    # Sum of a_(j-1)/m_j is at most 2/sqrt(M).
    assert F(404*L*2, 2**30) < F(1,1000)
    print("Degree, matching and context estimates checked at levels 1 through 1000.")

if __name__ == "__main__":
    norm_check()
    disintegration_check()
    context_check()
    scale_check()
