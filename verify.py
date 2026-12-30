"""Finite algebra checks for the accompanying research note. Python 3.8+.

The cycle relations and geometric assumptions are inputs. Only the operations
in this file are checked. There is no use of a proof assistant or network.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb

if not __debug__:
    raise SystemExit("This script needs assertions enabled.")


def support_and_degrees():
    # Absolute codimension equals four plus the sum of operator shifts.
    shift = {"A": -2, "D": -1, "L": 1}
    rel = ("ALLA", "DLD", "AA", "DD", "DA", "DLA", "DLLA")
    cs = [4 + sum(shift[x] for x in word) for word in rel]
    assert cs == [2, 3, 0, 2, 1, 2, 3]
    assert [c - 2 for c in cs] == [0, 1, -2, 0, -1, 0, 1]
    # Source and target are 1<a> or h^1(C)<a>. An axis of curve type
    # rules out codimension zero. Equal-degree faithfulness is geometric.
    pieces = [(t, a) for t in (0, 1) for a in range(-8, 9)]
    def possible(src, dst):
        t, a = src
        v, b = dst
        codim = t+a-b
        return int(t+v > 0) <= codim <= t+v
    for (t, a), (v, b) in product(pieces, repeat=2):
        if possible((t, a), (v, b)):
            assert 2*b+v <= 2*a+t
    both = set()
    for t, a in pieces:
        if t <= 4-a <= 4+t and t <= t+a <= 4+t:
            both.add(2*a+t)
    assert both == set(range(9))
    # Each pair of consecutive links v_{i+1} u_i contains a zero
    # realization, so the two-step composite strictly lowers degree.
    states = both
    for k in range(1, 10):
        states = {j for j in both if any(j < i for i in states)}
        assert states == set(range(9-k))
    assert not states and 2*9+1 == 19
    # Conditional check of the (B) index ranges from the Lefschetz shifts.
    possible_indices = {0: {0}, 1: {1, 2}}
    for r in (2, 3, 4):
        indices = set()
        for i in range(9):
            if i < 4:
                if r+4-i <= 4:
                    indices.add(i)
            elif i == 4:
                indices.add(i)
            else:
                j, s = 8-i, r-(i-4)
                if s >= 0 and (s >= 2 or j in possible_indices[s]):
                    indices.add(i)
        assert indices <= set(range(r, 2*r+1))
        possible_indices[r] = indices
    print("1. Boundary codimensions, degree descent, exponent 19 and index bounds passed.")


def reduce_word(w):
    # Only applications of individual equalities of (8). A zero result
    # certifies the corresponding reduction, without presuming confluence.
    kills = ("AA", "DD", "DA", "AD", "DLA", "ALD", "DLLA", "ALLD")
    while True:
        if any(k in w for k in kills):
            return None
        new = w.replace("ALLA", "A").replace("DLD", "D")
        if new == w:
            return w
        w = new


class Words:
    def __init__(self, terms):
        dic = defaultdict(Q)
        for word, value in terms:
            w = reduce_word(word)
            if w is not None:
                dic[w] += value
        self.t = {k: v for k, v in dic.items() if v}

    def __add__(self, other):
        return Words(list(self.t.items())+list(other.t.items()))

    def __sub__(self, other):
        return self+other.scale(-1)

    def scale(self, c):
        return Words((k, v*c) for k, v in self.t.items())

    def __mul__(self, other):
        return Words((x+y, a*b) for x, a in self.t.items() for y, b in other.t.items())

    def transpose(self):
        return Words((w[::-1], v) for w, v in self.t.items())

    def __eq__(self, other):
        return self.t == other.t


def orthogonal_pairs():
    one, A, D, L = (Words([(k, Q(1))]) for k in ("", "A", "D", "L"))
    zero = Words([])
    def pair(p):
        q = p.transpose()
        assert p*p == p and q*p == zero
        correction = (p*q).scale(Q(1, 2))
        return p-correction, q-correction
    p, r = pair(A*L*L)
    rest = one-p-r
    assert rest*D == D and D*rest == D
    q, s = pair(D*L*rest)
    mids = [p, q, rest-q-s, s, r]
    total = zero
    for i, x in enumerate(mids):
        assert x.transpose() == mids[4-i]
        assert x != zero
        total = total+x
        for j, y in enumerate(mids):
            assert x*y == (x if i == j else zero), (i, j, (x*y).t)
    assert total == one
    for low, high, inv, op in [(p, r, A, L*L), (q, s, D, L)]:
        assert low*inv*high == inv
        directed = high*op*low
        assert inv*directed == low and directed*inv == high
    # Without the half-correction the opposite product need not vanish.
    raw = A*L*L
    assert raw*raw.transpose() != zero
    print("2. Noncommuting reductions from (8): 25 products, transpose and both inverses passed.")


def mul(p, q, cap=None):
    length = len(p)+len(q)-1
    if cap is not None:
        length = min(length, cap)
    ans = [0]*length
    for i, x in enumerate(p):
        for j, y in enumerate(q[:max(0, length-i)]):
            ans[i+j] += x*y
    return ans


def jets(p, a, n):
    # Coefficients of 1,t,...,t^(n-1) in p(a+t), without division.
    return [sum(comb(i, j)*a**(i-j)*p[i] for i in range(j, len(p))) for j in range(n)]


def chinese_remainders():
    roots = list(range(-4, 5))
    n = 19
    size = len(roots)*n
    powers = {a: [comb(n, j)*(-a)**(n-j) for j in range(n+1)] for a in roots}
    polynomials = {}
    for a in roots:
        m = [1]
        for b in roots:
            if b != a:
                m = mul(m, powers[b])
        t = jets(m, a, n)
        v = [Q(1, t[0])]
        for i in range(1, n):
            v.append(-sum(t[j]*v[i-j] for j in range(1, i+1))/t[0])
        # Shift the local inverse from t to z-a and multiply by m(z).
        shifted = jets(v, -a, n)
        p = mul(m, shifted)
        assert len(p) == size
        # Clear denominators for the independent check at every root.
        den = 1
        from math import gcd
        for x in p:
            den = den*x.denominator//gcd(den, x.denominator)
        num = [int(x*den) for x in p]
        assert all(Q(y, den) == x for x, y in zip(p, num))
        for b in roots:
            assert jets(num, b, n) == [den*int(b == a)]+[0]*(n-1)
        polynomials[a] = p
    assert [sum(polynomials[a][k] for a in roots) for k in range(size)] == [1]+[0]*(size-1)
    for a in roots:
        assert [(-1)**k*x for k, x in enumerate(polynomials[a])] == polynomials[-a]
    print("3. All 1,539 rational CRT conditions, polynomial sum and reflection passed.")


def rank(matrix):
    a = [list(map(Q, row)) for row in matrix]
    d = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(d, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[d] = a[d], a[pivot]
        for i in range(d+1, len(a)):
            f = a[i][j]/a[d][j]
            a[i] = [u-f*v for u, v in zip(a[i], a[d])]
        d += 1
    return d


def higgs():
    # Evaluate the two possible orders of applying the weight-one maps
    # on the two Hodge factors. Examples include a non-injective control.
    def check(a, b):
        m, n = len(a), len(b)
        pairs = list(product(range(m), range(n)))
        direct, twice = [], []
        for i, j in pairs:
            direct.append([2*a[i][k]*b[j][l] for k, l in pairs])
            row = []
            for k, l in pairs:
                first = sum((i == u)*b[j][v]*a[u][k]*(v == l) for u, v in pairs)
                second = sum(a[i][u]*(j == v)*(u == k)*b[v][l] for u, v in pairs)
                row.append(first+second)
            twice.append(row)
        assert twice == direct
        assert rank(twice) == rank(a)*rank(b)
        return rank(twice)
    assert check([[2]], [[3]]) == 1
    assert check([[2, 1], [1, 3]], [[3, 1], [1, 1]]) == 4
    assert check([[1, 1], [1, 1]], [[1, 0], [0, 1]]) == 2
    assert check([[0]], [[2]]) == 0
    # For a repeated elliptic factor T -> (theta x 1 + 1 x theta)T,
    # the alternating line is killed and the top has a nonzero second image.
    states = list(product(range(2), repeat=2))
    def act(v):
        return [sum(x*((a == 0 and i == 1 and b == j)+(b == 0 and j == 1 and a == i))
                    for x, (a, b) in zip(v, states)) for i, j in states]
    assert act([0, 1, -1, 0]) == [0]*4
    assert act(act([1, 0, 0, 0])) == [0, 0, 0, 2]
    # For D=E, contract the determinant tensor in V_E x W, with a
    # separate, constant two-dimensional factor V_0 (Section 6.1).
    # Contracting W spans V_E x V_0. Contracting V_0 spans only the line.
    eps = [[0, 1], [-1, 0]]
    bad = [[eps[i][j]*(k == t) for i, k in states] for t, j in states]
    good = [[eps[i][j]*(k == t) for i, j in states] for t, k in states]
    assert rank(bad) == 4 and rank(good) == 1
    assert all(act(row) == [0]*4 for row in good)
    print("4. Higgs maps, rank loss, repeated factors and contraction ranks 4 and 1 passed.")


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def coprime(p, q):
    a, b = list(map(Q, p)), list(map(Q, q))
    while b:
        while len(a) >= len(b):
            c = a[-1]/b[-1]
            offset = len(a)-len(b)
            for i, x in enumerate(b):
                a[i+offset] -= c*x
            trim(a)
        a, b = b, a
    return len(a) == 1


def example():
    branch = [1]
    for r in range(6):
        branch = mul(branch, [-r, 1])
    discs = []
    for m, c in [(3, 1), (4, 2)]:
        f = [27*c*c]+[0]*(12*m-1)+[4]
        assert f[-1] and len(f)-1 == 12*m
        assert coprime(f, [i*f[i] for i in range(1, len(f))])
        assert coprime(f, branch)
        discs.append(f)
    assert coprime(*discs)
    b, m1, m2 = 2, 3, 4
    d1, d2 = 2*m1, 2*m2
    r = (b-1)+m1+m2
    assert r+1 + max(0, r-(b+1)+1) == b-1+d1+d2 == 15
    print("5. Weierstrass discriminants, branch locus and the two section counts passed (15).")


def enlarged_and_local():
    # Section 6.2. For t=2 use a transcendental summand of a product
    # of two curves. The geometric vanishings are input, not conclusions.
    pure = list(product(range(3), range(-8, 9)))
    route = [(t, a) for t, a in pure if 4-a >= t and t+a >= t]
    assert route == [(t, a) for t in range(3) for a in range(5-t)]
    assert {2*a+t for t, a in route} == set(range(9))
    for (d, a), (e, b) in product(pure, repeat=2):
        if d+a-b >= max(d, e):
            assert d+2*a >= e+2*b
            assert (d+2*a == e+2*b) == (d == e and a == b)
    # Longest possible product of the realization-zero square, for
    # several possible diagonal nilpotence bounds m. Equal-degree
    # steps must involve identical pieces and m in a row give zero.
    for m in (1, 2, 3, 6):
        states = {(8, 0)}
        for j in range(9*m):
            lower = {(d-1, 0) for d, k in states if d}
            same = {(d, k+1) for d, k in states if k+1 < m}
            states = lower | same
            if j+1 < 9*m:
                assert states
        assert not states and 2*(j+1)+1 == 18*m+1
    # Section 8.1. A single transvection still has a fixed vector.
    # Two with distinct invariant lines test the irreducible case.
    for p in (1, 2, 7):
        t = [[0, p], [0, 0]]
        u = [[0, 0], [-p, 0]]
        assert rank(t) == rank(u) == 1
        assert rank(t+u) == 2
        # If a power is trivial on the target, the intertwiner B
        # satisfies B(T^p-1)=0. Its columns cannot be independent.
        for row in product(range(-2, 3), repeat=2):
            if all(sum(row[j]*t[j][k] for j in range(2)) == 0
                   for k in range(2)):
                assert row[0] == 0
    print("6. Extended degree order, sample exponents and local transvection ranks passed.")


def tensor_summand():
    # The group algebra of the two inversions, indexed by their exponents
    # modulo two, in order 00, 01, 10, 11.
    def convolution(x, y):
        return [sum(x[i]*y[i ^ j] for i in range(4)) for j in range(4)]
    eta = [Q(1, 4), Q(-1, 4), Q(-1, 4), Q(1, 4)]
    assert convolution(eta, eta) == eta
    for a, b in product((-1, 1), repeat=2):
        val = sum(c*a**(i//2)*b**(i%2) for i, c in enumerate(eta))
        assert val == int(a == b == -1)
    trace = convolution(convolution(eta, [1, 0, 0, 1]), eta)
    assert trace == [2*x for x in eta]
    for deg in (Q(1), Q(9), Q(5, 7)):
        assert [deg*x/4 for x in trace] == [deg*x/2 for x in eta]
        assert (2/deg)**2*(deg/2) == 2/deg
    # At a simple node the moving elliptic monodromy is a nontrivial
    # transvection and the other factor is trivial. The invariant stalk
    # on the rank-four tensor has dimension two.
    pairs = list(product(range(2), repeat=2))
    t = [[1, 1], [0, 1]]
    nmat = [[(t[i][k]-(i == k))*(j == l) for k, l in pairs] for i, j in pairs]
    stalk = 4-rank(nmat)
    assert stalk == 2
    b, d, f = 2, 6, 8
    punctures = 12*(d+f)
    chi = 4*(2-2*b-punctures)+punctures*stalk
    h30 = b-1+d+f
    h21 = Q(-chi, 2)-h30
    assert (punctures, -chi) == (168, 344)
    assert (h30, h21, h21, h30) == (15, 157, 157, 15)
    assert h21 == 3*(b-1)+11*(d+f)
    print("7. Two involutions, trace normalization and rank-344 Hodge counts passed.")


if __name__ == "__main__":
    for test in (support_and_degrees, orthogonal_pairs, chinese_remainders, higgs, example, enlarged_and_local,
                 tensor_summand):
        test()
    print("All finite checks passed. No geometric or Chow identity was assumed to follow from these tests.")
