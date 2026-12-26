"""Checks for "The Number 42: Spectral Bases, the (2,3,7) Triangle, and Hurwitz's Bound".
Standard library only.  Usage: python3 verify42.py [N]   (default N = 100000)"""
import sys
from math import gcd, prod
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
N = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
spf = list(range(N + 1))
for i in range(2, int(N**.5) + 1):
    if spf[i] == i:
        for j in range(i*i, N + 1, i):
            if spf[j] == j: spf[j] = i
def parts(n):
    Q = []
    while n > 1:
        p, q = spf[n], 1
        while n % p == 0: n //= p; q *= p
        Q.append(q)
    return Q
def spectral(Q):
    n = prod(Q); a = [pow(n//q, -1, q) for q in Q]
    s = [x*(n//q) for x, q in zip(a, Q)]
    return a, s, (sum(s) - 1)//n
fam, plus, minus = defaultdict(list), [], []
for n in range(2, N + 1):
    Q = parts(n)
    if len(Q) < 2: continue
    a, s, k = spectral(Q)
    assert sum(s) == k*n + 1 and 1 <= k <= len(Q) - 1
    fam[tuple(sorted(s))].append(n)
    if all(x == 1 for x in a): plus.append(n)
    if all(x == q - 1 for x, q in zip(a, Q)): minus.append(n)
iso = sorted((v, k) for k, v in fam.items() if len(v) > 1)
print("isospectral families up to", N, ":", len(iso))
for v, b in iso[:8]: print("  ", v, b, "indices", [(sum(b)-1)//n for n in v])
print("all a_i = 1      :", plus)
print("all a_i = q_i - 1:", minus)
print("families whose least member is in the second list:", [v for v, b in iso if v[0] in minus])
# coprime triples with |1/a+1/b+1/c - 1| = 1/abc
T = [(t, F(1,t[0])+F(1,t[1])+F(1,t[2])-1) for t in combinations(range(2, 120), 3)
     if gcd(t[0],t[1]) == gcd(t[0],t[2]) == gcd(t[1],t[2]) == 1]
print("unimodular triples:", [(t, str(x)) for t, x in T if abs(x) == F(1, prod(t))])
print("primary pseudoperfect numbers: r, n, n mod 8, index, SB(2n) = SB(n)?")
for Q in ([2,3],[2,3,7],[2,3,7,43],[2,3,11,23,31],[2,3,11,23,31,47059],[2,3,11,17,101,149,3109],
          [2,3,11,23,31,47059,2217342227,1729101023519]):
    n = prod(Q); assert sum(F(1,p) for p in Q) + F(1,n) == 1
    a, s, k = spectral(Q); assert s == [n - n//p for p in Q] and k == len(Q) - 1
    print("  ", len(Q), n, n % 8, k, sorted(s) == sorted(spectral([4] + Q[1:])[1]))
# twist of the canonical bundle: K = L0 (x) O(k), and the parity rule for lifting
print("n, t, lifts to 2n, lifts to 4n, -n*chi, twist k")
for Q in ([2,3,7],[2,3,7,43],[2,3,11,23,31],[2,3,11,23,31,47059],[2,3,11,17,101,149,3109]):
    n, r = prod(Q), len(Q); a, s, k = spectral(Q); chi = 2 - sum(1 - F(1,p) for p in Q)
    t = sum(p % 4 == 3 for p in Q); L = [sorted(spectral([c] + Q[1:])[1]) == sorted(s) for c in (4, 8)]
    assert -n*chi == (r-3)*n + 1 and k - 2 == r - 3 and L[0] == (t % 2 == 0) and not L[1]
    print("  ", n, t, L, -n*chi, k - 2)
for Q in ([2,3,5],[2,3,11,13],[2,3,7,41],[2,3,11,17,59]):          # Giuga: K^-1 = L0 (x) O(kappa+2-r)
    n, r = prod(Q), len(Q); a, s, k = spectral(Q); chi = 2 - sum(1 - F(1,p) for p in Q)
    assert set(a) == {1} and chi == F(1,n) + (k + 2 - r); print("   Giuga", n, "twist", k + 2 - r)
