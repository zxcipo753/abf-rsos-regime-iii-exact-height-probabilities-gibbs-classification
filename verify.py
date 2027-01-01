#!/usr/bin/env python3
"""Finite checks for the ABF proof. Python 3.8+, standard library only."""

import cmath
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

pi = math.pi
exp = cmath.exp
prod = math.prod
TABLES = "--tables" in sys.argv


def require(condition, detail="finite check failed"):
    """Keep each numerical test active under optimized Python."""
    if not condition:
        raise AssertionError(detail() if callable(detail) else detail)


def near(a, b=0, tol=3.0e-9):
    require(all(math.isfinite(abs(z)) for z in (a, b, tol)), (a, b, tol))
    require(abs(a - b) <= tol * max(1.0, abs(a), abs(b)), (a, b, abs(a - b)))


def adj(r, a):
    return tuple(b for b in (a - 1, a + 1) if 0 < b < r)


def words(r, n, b):
    a = [(b,)]
    for _ in range(n):
        a = [v + (j,) for v in a for j in adj(r, v[-1])]
    return a


def transpose(A, adjoint=False):
    return [[v.conjugate() if adjoint else v for v in col] for col in zip(*A)]


def mm(A, B):
    t = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in t] for row in A]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def lin(a, A, b, B):
    return [[a * x + b * y for x, y in zip(row, col)] for row, col in zip(A, B)]


def matcheck(A, B, tol=3.0e-9):
    require(len(A) == len(B) and len(A[0]) == len(B[0]))
    for row, col in zip(A, B):
        require(len(row) == len(col) == len(A[0]), "ragged matrix")
        for a, b in zip(row, col):
            near(a, b, tol)


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def norm(A):
    return max(sum(abs(a) for a in row) for row in A)


class Model:
    def __init__(self, r, p):
        self.r = r
        self.p = p
        self.L = -math.log(p) * r / (2 * pi)
        self.x = math.exp(-2 * pi / self.L)
        self.H = range(1, r)
        self.q = [p**i for i in range(1, 60) if p**i > 1.0e-26]
        self.raw1 = self.raw(1)
        # Keep cached weights local to one pair of model parameters.
        self.s = lru_cache(None)(self.s)
        self.K = lru_cache(None)(self.K)
        self.W = lru_cache(None)(self.W)
        self.G = lru_cache(None)(self.G)

    def raw(self, a):
        y = pi * a / self.r
        c = 2 * cmath.cos(2 * y)
        return cmath.sin(y) * prod(1 - w * c + w * w for w in self.q)

    def s(self, a):
        return self.raw(a) / self.raw1

    def E(self, a):
        x, r = self.x, self.r
        return prod(
            (1 - x ** (r * j + a)) * (1 - x ** (r * (j + 1) - a)) * (1 - x ** (r * (j + 1)))
            for j in range(30)
        )

    def phase(self, a):
        return 1j**a * self.E(a) ** (0.5j * self.L)

    def K(self, t):
        x, r = self.x, self.r
        k = sum(
            (x**j + x ** ((r - 1) * j))
            / (j * (1 - x ** (r * j)))
            * (1 - (x ** (j * t) + x ** (j * (1 - t))) / (1 + x**j))
            for j in range(1, 100)
        )
        return exp(k) * x ** ((t * t - t) / (2 * r))

    def W(self, t, a, b, c, d):
        if any(abs(i - j) != 1 for i in (a, d) for j in (b, c)):
            return 0j
        s = self.s
        if a != d:
            return s(1 - t)
        if b != c:
            return s(t) * (s(b) * s(c)) ** 0.5 / s(a)
        return s(a + t * (b - a)) / s(a)

    def G(self, t, a, b, c, d):
        s = self.s
        return self.W(t, a, b, c, d) * (s(a) * s(d) / (s(b) * s(c))) ** (t / 2) / self.K(t)

    def rho(self, z):
        return self.s(1 - z) * self.s(1 + z)

    def block(self, t, a, d, f, flip=False):
        hs = [v for v in adj(self.r, a) if abs(v - d) == 1]
        return [[f(t, b, a, d, c) if flip else f(t, a, b, c, d) for b in hs] for c in hs]

    def X(self, z, paths, i):
        return [
            [
                self.W(z, a[i - 1], a[i], b[i], a[i + 1])
                if a[:i] + a[i + 1 :] == b[:i] + b[i + 1 :]
                else 0
                for b in paths
            ]
            for a in paths
        ]

    def local(self):
        y = 0.291
        for a in self.H:
            j = lambda x: x * x / (2 * self.r) - x / 2
            near(self.s(a), self.x ** (j(a) - j(1)) * self.E(a) / self.E(1))
            for d in self.H:
                if abs(a - d) not in (0, 2):
                    continue
                for flip in (0, 1):
                    A = self.block(flip + 1j * y, a, d, self.G, flip)
                    matcheck(mm(A, transpose(A, True)), eye(len(A)))

                    # Crossing gauge without K. Compute both Gram matrices
                    # from W before comparing with the scalar in the table.
                    def crossing_weight(t, nw, ne, sw, se):
                        S = self.s
                        return self.W(t, nw, ne, sw, se) * (
                            S(nw) * S(se) / (S(ne) * S(sw))
                        ) ** (t / 2)

                    B = self.block(flip + 1j * y, a, d, crossing_weight, flip)
                    gram = mm(B, transpose(B, True))
                    matcheck(gram, [[v * self.rho(1j * y) for v in row] for row in eye(len(A))])
                for b in adj(self.r, a):
                    for c in adj(self.r, a):
                        if abs(b - d) != 1 or abs(c - d) != 1:
                            continue
                        t = 0.365 + 0.112j
                        val = self.G(t, a, b, c, d)
                        near(val, self.G(1 - t, b, a, d, c))
                        P = self.phase
                        near(
                            self.G(t + self.L * 1j, a, b, c, d),
                            -val * P(a) * P(d) / P(b) / P(c),
                        )
                for z in (0.121, 0.83 - 0.17j):
                    m = self.block(z, a, d, self.W)
                    n = self.block(-z, a, d, self.W)
                    matcheck(
                        mm(m, n),
                        [
                            [self.rho(z) * int(i == j) for j in range(len(m))]
                            for i in range(len(m))
                        ],
                    )
            for v in self.H:
                paths = [w for w in words(self.r, 3, a) if w[-1] == v]
                if not paths:
                    continue
                X = lambda z, i, paths=paths: self.X(z, paths, i)
                t, u = 0.271 - 0.08j, 0.324 + 0.065j
                matcheck(
                    mm(mm(X(t, 1), X(t + u, 2)), X(u, 1)), mm(mm(X(u, 2), X(t + u, 1)), X(t, 2))
                )
                if abs(a - v) == 1:
                    q = [[(self.s(h[1]) / self.s(a)) ** 0.5 if h[2] == a else 0] for h in paths]
                    p = [
                        [self.rho(t) * (self.s(h[2]) / self.s(v)) ** 0.5 if h[1] == v else 0]
                        for h in paths
                    ]
                    matcheck(mm(X(t, 1), mm(X(t + 1, 2), q)), p)
        if TABLES:
            z = self.rho(1j * y).real
            print(f"r={self.r}  p={self.p}  x={self.x:.12g}  y={y}")
            print(
                "a   choices   left rho   right rho   normalized squared   Re(P_a)    Im(P_a)"
            )
            for a in self.H:
                g = self.phase(a)
                print(
                    f"{a}      {len(adj(self.r, a))}      {z:.8f}  {z:.8f}        1,1          "
                    f"{g.real:+.8f}  {g.imag:+.8f}"
                )
            print("Unequal spectators at distance two have one choice with the same scalars.")

    def row(self, t, out, inp, G=False, delta=None):
        f = self.G if G else self.W
        return [
            [
                prod(
                    f(t + (delta[j] if delta else 0), a[j], a[j + 1], b[j], b[j + 1])
                    for j in range(len(a) - 1)
                )
                for b in inp
            ]
            for a in out
        ]

    def Hbd(self, b, a, z, xi):
        s = self.s
        e = a - b
        return (s(a) / s(b)) ** 0.5 * s(z + e * xi) * s(z - e * (b + xi))

    def D(self, v, b, c, delta):
        r = self.r
        n = len(delta)
        outer = [h for h in words(r, n, b) if h[-1] == b]
        mid = [h for a in adj(r, b) for h in words(r, n, a) if abs(h[-1] - b) == 1]
        A = self.row(1 - v, outer, mid, delta=delta)
        B = self.row(v, mid, outer, delta=delta)
        for h, row in zip(mid, B):
            g = self.Hbd(b, h[0], 1 - v, (c - b) / 2) * self.Hbd(b, h[-1], v, (c - b) / 2)
            for j in range(len(row)):
                row[j] *= g
        return mm(A, B)

    def detfactor(self, z, delta, b=None, c=None):
        s = self.s
        if b is None:
            return prod(self.rho(z + d) for d in delta)
        xi = (c - b) / 2
        boundary = (s(z - xi) * s(z + xi) * s(z - b - xi) * s(z + b + xi)) ** 2
        return (
            boundary
            * s(2 * z - 2)
            * s(2 * z + 2)
            / s(2 * z - 1)
            / s(2 * z + 1)
            * prod(self.rho(z + d) * self.rho(z - d) for d in delta)
        )

    def hierarchy(self, T, d):
        z = 0.137 + 0.082j
        A = T(z)
        B = T(z + 0.22)
        matcheck(mm(A, B), mm(B, A), 2.0e-8)
        C, C1 = eye(len(A)), A
        scale = norm(A)
        prev = 1
        for j in range(1, self.r - 1):
            V = T(z + j)
            dd = d(z + j - 1)
            C, C1 = C1, lin(1, mm(C1, V), -dd, C)
            prev, scale = scale, scale * norm(V) + abs(dd) * prev
        require(norm(C1) <= 1.0e-10 * scale, lambda: (self.r, norm(C1) / scale))

    def end_cups(self, b, c):
        """Test the two different end contractions before dividing by the swap."""
        v = 0.137 + 0.082j
        xi = (c - b) / 2
        heights = adj(self.r, b)
        weight = lambda a: (self.s(a) / self.s(b)) ** 0.5
        H = lambda a, z: self.Hbd(b, a, z, xi)
        U = prod(self.s(v + e * xi) * self.s(v - e * (b + xi)) for e in (-1, 1))
        for a in heights:
            right = sum(
                H(a, v) * H(e, v + 1) * self.W(-2 * v, a, b, b, e) * weight(e)
                for e in heights
            )
            left = sum(
                weight(e) * H(e, 1 - v) * H(a, -v) * self.W(2 * v, e, b, b, a)
                for e in heights
            )
            near(right, weight(a) * self.s(2 * v + 2) * U)
            near(left, weight(a) * self.s(2 - 2 * v) * U)
            near(
                left * right / (weight(a) ** 2 * self.rho(2 * v)),
                self.detfactor(v, [], b, c),
            )

    def folded(self):
        r = self.r
        delta = [0.029j, -0.113j, 0.057j, 0.09j]
        cyc = [h for a in self.H for h in words(r, 4, a) if h[-1] == a]
        self.hierarchy(
            lambda z: self.row(z, cyc, cyc, delta=delta), lambda z: self.detfactor(z, delta)
        )
        for b in self.H:
            for c in adj(r, b):
                self.end_cups(b, c)
                T = lambda z, b=b, c=c: self.D(z, b, c, delta)
                d = lambda z, b=b, c=c: self.detfactor(z, delta, b, c)
                self.hierarchy(T, d)
                z = 0.24 + 0.073j
                matcheck(T(z), T(1 - z))
                matcheck(T(z), transpose(T(z.conjugate()), True))
                for y in delta + [-entry for entry in delta]:
                    matcheck(
                        mm(T(y), T(1 + y)), [[d(y) * i for i in row] for row in eye(len(T(y)))]
                    )
                y = 0.131j
                z = 0.5 + y
                S = lambda k: [h for h in words(r, 4, k) if h[-1] == k]
                A = self.row(z, S(c), S(b), True)
                scale = self.s(b) * self.s(c) * self.K(z) ** 8
                matcheck(
                    self.D(0.5, b, c, [y] * 4),
                    [[v * scale for v in row] for row in mm(transpose(A, True), A)],
                )
                # A four-row, four-column cylinder with both exterior rows pinned.
                V = self.row(z, cyc, cyc, True)
                vec = [int(w == (b, c, b, c, b)) for w in cyc]
                u = mm(mm(V, V), [[j] for j in vec])
                Q = mm(transpose(A, True), A)
                near(sum(abs(j[0]) ** 2 for j in u), tr(mm(Q, Q)))


def hist(r, b, c, m, K):
    d = Counter({(b, c, 0): 1})
    for j in range(m, 0, -1):
        u = Counter()
        for (v, w, k), cnt in d.items():
            for h in adj(r, v):
                e = k + j * (h != w)
                if e <= K:
                    u[h, v, e] += cnt
        d = u
    out = Counter()
    for (a, _, k), cnt in d.items():
        out[a, k] += cnt
    return out


def single_tail_check(r, b, c):
    """Group paths by energy and the position of the sole late straight step."""
    last = 8
    paths = []
    for a in range(1, r):
        for h in words(r, last + 1, a):
            if h[-2:] == (b, c):
                steps = tuple(j for j in range(1, last + 1) if h[j - 1] != h[j + 1])
                paths.append((a, steps))
    for m in range(0, last, 2):
        direct = Counter()
        for a, steps in paths:
            late = [j for j in steps if j > m]
            if len(late) == 1:
                direct[late[0], a, sum(steps)] += 1
        expected = Counter()
        for j in range(m + 1, last + 1):
            d, e = (2 * c - b, c) if j % 2 else (b, 2 * b - c)
            if 0 < d < r and e in adj(r, d):
                for (a, energy), count in hist(r, d, e, m, m * (m + 1) // 2).items():
                    expected[j, a, energy + j] += count
        require(direct == expected, (r, b, c, m, "single late straight step"))


def quotient_check(r):
    # Rescaled cup relations identify paths which differ at a single local
    # reversal, killing the component at a forced reversal.
    for a in range(1, r):
        for k in range(r):
            paths = words(r, k, a)
            for b in range(1, r):
                todo = {h for h in paths if h[-1] == b}
                dim = 0
                while todo:
                    queue = [todo.pop()]
                    killed = False
                    for h in queue:
                        for i in range(1, k):
                            if h[i - 1] != h[i + 1]:
                                continue
                            other = 2 * h[i - 1] - h[i]
                            if not 0 < other < r:
                                killed = True
                                continue
                            j = h[:i] + (other,) + h[i + 1 :]
                            if j in todo:
                                todo.remove(j)
                                queue.append(j)
                    dim += int(not killed)
                expected = (
                    abs(a - b) <= k and (a - b - k) % 2 == 0 and k + 2 <= a + b <= 2 * r - 2 - k
                )
                require(dim == int(expected), (r, k, a, b, dim))


def direct_energy_table(r):
    result = Counter()
    for a in range(1, r):
        for h in words(r, 13, a):
            cost = sum(j for j in range(1, 13) if h[j - 1] != h[j + 1])
            if cost > 12:
                continue
            result[h[-2], h[-1], a, cost] += 1
            # An identity sweep copies the initial path on successive
            # antidiagonals. Check the face count directly on a 12-square.
            g = h + tuple(h[12 + (k % 2)] for k in range(14, 25))
            visited = sum(g[i + j] != g[i + j + 2] for i in range(12) for j in range(12))
            require(visited == cost)
    return result


def pathcheck(model):
    r = model.r
    direct = direct_energy_table(r)
    quotient_check(r)
    if TABLES:
        print("b c a | coefficients of x^0 through x^12")
    for b in model.H:
        for c in adj(r, b):
            single_tail_check(r, b, c)
            brute = Counter()
            for h in product(model.H, repeat=4):
                h = h + (b, c)
                if all(abs(u - v) == 1 for u, v in zip(h, h[1:])):
                    k = sum(j for j in range(1, 5) if h[j - 1] != h[j + 1])
                    brute[h[0], k] += 1
            require(brute == hist(r, b, c, 4, 20))
            H = hist(r, b, c, 12, 12)
            require(all(H[a, k] == direct[b, c, a, k] for a in model.H for k in range(13)))
            require(H == hist(r, b, c, 14, 12) == hist(r, b, c, 26, 12))
            require(H[b, 0] == 1 and sum(v for (a, j), v in H.items() if not j) == 1)
            require(all((a - b - 2 * k) % 4 == 0 for (a, k) in H))
            require(hist(r, r - b, r - c, 12, 12) == Counter(
                {(r - a, k): v for (a, k), v in H.items()}
            ))
            if TABLES:
                for a in model.H:
                    if (a - b) % 2 == 0:
                        print(b, c, a, "|", *(H[a, k] for k in range(13)))
    for parity in [0, 1]:
        intervals = [(k, k + 1) if k % 2 == parity else (k + 1, k) for k in range(1, r - 1)]
        rows = [pathvec(model, b, c, 90) for b, c in intervals]
        for u, v in zip(rows, rows[1:]):
            for a in model.H:
                for d in model.H:
                    if a < d and a % 2 == d % 2 == parity:
                        require(u[a] * v[d] > u[d] * v[a])


def matching_check():
    """Integer-scaled W_m, omitting the common positive row factors E_a."""
    for r, parity in product(range(4, 11), (0, 1)):
        edges = [(i, i + 1) if i % 2 == parity else (i + 1, i) for i in range(1, r - 1)]
        heights = sorted({b for b, _ in edges})
        counts = [hist(r, b, c, 8, 36) for b, c in edges]
        for x, y in ((1, 2), (2, 3), (9, 10)):
            W = [[int(a == b) for b, _ in edges] for a in heights]
            for step in range(1, 33):
                # At an odd step a move keeps c fixed, at an even step b.
                same = step % 2
                M = [
                    [y**step if u == v else x**step if u[same] == v[same] else 0
                     for u in edges]
                    for v in edges
                ]
                W = mm(W, M)
                if step == 8:
                    for a, row in zip(heights, W):
                        for val, col in zip(row, counts):
                            expected = sum(col[a, k] * x**k * y**(36 - k) for k in range(37))
                            require(val == expected, (r, a, x, y, "matching"))
                if step % 2 == 0 and len(heights) == 2:
                    for i, (b, c) in enumerate(edges[1:-1], 1):
                        def minor(u):
                            j, k = sorted((i, edges.index(u)))
                            return W[0][j] * W[1][k] - W[0][k] * W[1][j]

                        A, C = minor((2 * c - b, c)), minor((b, 2 * b - c))
                        require(y * A > x * C >= 0, (r, b, c, step, x, y))
            for a, b in combinations(W, 2):
                for i, j in combinations(range(len(edges)), 2):
                    require(a[i] * b[j] > b[i] * a[j])
            for a, b, c in combinations(W, 3):
                for i, j, k in combinations(range(len(edges)), 3):
                    det = (
                        a[i] * (b[j] * c[k] - b[k] * c[j])
                        - a[j] * (b[i] * c[k] - b[k] * c[i])
                        + a[k] * (b[i] * c[j] - b[j] * c[i])
                    )
                    require(det > 0, (r, i, j, k, x, y))


def normalize(v):
    Z = sum(v)
    require(Z > 0)
    return [a / Z for a in v]


def pathvec(model, b, c, m):
    require(m % 2 == 0)
    vec = {(b, c): 1.0}
    for j in range(m, 0, -1):
        out = defaultdict(float)
        for (v, w), p in vec.items():
            for u in adj(model.r, v):
                out[u, v] += p * model.x ** (j * (u != w))
        vec = out
    return normalize(
        [sum(p for (h, v), p in vec.items() if h == a) * model.E(a) for a in range(model.r)]
    )


def tv(a, b):
    return 0.5 * sum(abs(u - v) for u, v in zip(a, b))


def physical(model, b, c, n, t, gauge=False):
    """n by n faces. Retain all four pinned sides, including corner faces."""
    require(n % 2 == 0)
    f = model.G if gauge else model.W
    w = lambda i, j: (b, c)[(i + j) % 2]
    d = {(tuple(w(0, j) for j in range(n + 1)), 0): 1.0}
    for i in range(1, n + 1):
        d = {(h + (w(i, n),), a): v for (h, a), v in d.items()}
        for j in range(n, 0, -1):
            vals = defaultdict(float)
            for (h, a), v in d.items():
                left, up, right = h[j - 1 : j + 2]
                cand = (w(i, j - 1),) if j == 1 or i == n else adj(model.r, left)
                for u in cand:
                    if abs(u - left) != 1 or abs(u - right) != 1:
                        continue
                    z = f(t, left, up, u, right)
                    require(abs(z.imag) < 1.0e-12 and z.real > 0)
                    center = u if i == j - 1 == n // 2 else a
                    vals[h[:j] + (u,) + h[j + 1 :], center] += v * z.real
            d = vals
        d = {(h[1:], a): v for (h, a), v in d.items()}
    prob = [0.0] * model.r
    for (h, a), v in d.items():
        require(a and h == tuple(w(n, j) for j in range(n + 1)))
        prob[a] += v
    return normalize(prob), sum(prob)


def row_square(model, b, c, n, t):
    # Independent dense row contraction for small n.
    state = {(tuple((b, c)[i % 2] for i in range(n + 1)), 0): 1}
    for i in range(1, n + 1):
        B = (b, c)[i % 2]
        words_i = [h for h in words(model.r, n, B) if h[-1] == B]
        if i == n:
            words_i = [tuple((b, c)[j % 2] for j in range(n + 1))]
        u = defaultdict(float)
        for (a, tag), z in state.items():
            for row in words_i:
                val = prod(model.W(t, *a[j : j + 2], *row[j : j + 2]) for j in range(n))
                if val:
                    u[row, row[n // 2] if i == n // 2 else tag] += z * val.real
        state = u
    ans = [0.0] * model.r
    for (_, tag), val in state.items():
        ans[tag] += val
    return normalize(ans), sum(ans)


def squares(M):
    t = 0.368
    if TABLES:
        print("Physical squares, alternating exterior on the entire perimeter")
        print(f"t={t}, p={M.p}. Entries are Pr(center=b) at face sides 2,4,6,8,10,12")
        print("b c | physical sequence | TV(last, path length 96)")
    for b in M.H:
        for c in adj(M.r, b):
            n = 4
            a, z = physical(M, b, c, n, t)
            v, u = row_square(M, b, c, n, t)
            near(tv(a, v))
            near(z, u)
            ag, ug = physical(M, b, c, n, t, True)
            near(tv(ag, a))
            near(z, M.K(t) ** (n * n) * ug)
            ar, ur = physical(M, b, c, n, 1 - t)
            near(tv(ar, a))
            near(ur, z)
            row = [physical(M, b, c, n, t)[0] for n in (2, 4, 6, 8, 10, 12)]
            target = pathvec(M, b, c, 96)
            if (M.r, b, c) == (6, 1, 2):
                example = (row[-1][1], pathvec(M, b, c, 12)[1], target[1])
                printed = ("0.895338457", "0.761880983", "0.761880978")
                require(tuple(f"{x:.9f}" for x in example) == printed, example)
            # The last TV column is diagnostic, never an assertion of the limit.
            if TABLES:
                print(
                    b, c, "|", *(f"{v[b]:.9f}" for v in row), "|", f"{tv(row[-1], target):.5g}"
                )
    if TABLES:
        print("Separate path sequence, showing Pr(a=b) for even m=2,4,6,8,12,24,96")
    for b in M.H:
        for c in adj(M.r, b):
            v = [pathvec(M, b, c, h) for h in (2, 4, 6, 8, 12, 24, 96)]
            s = [M.E(i) for i in M.H]
            C = max(s) / min(s) * prod(1 + M.x**j for j in range(1, 100))
            for h, q in zip((2, 4, 6, 8, 12, 24), v):
                require(tv(q, v[-1]) <= C * M.x ** (h + 1) / (1 - M.x) + 1.0e-13)
            if TABLES:
                print(b, c, "|", *(f"{q[b]:.9f}" for q in v))


def conecheck(r):
    for n, a, pick in product((r, r + 1), (1, 2), range(16)):
        check_frame(r, n, a, pick)


def check_frame(r, n, a, pick):
    high = lambda i, j: r - 1 - ((r - 1 - a - i - j) % 2)
    low = lambda i, j: 1 + ((a + i + j - 1) % 2)

    def setv(i, j):
        g = (i >= n / 2) + 2 * (j >= n / 2)
        return high(i, j) if (pick >> g) & 1 else low(i, j)

    # Generate compatible boundary words with nontrivial corners.
    seeds = [(i, j, setv(i, j)) for i in (0, n) for j in (0, n)]

    def ext(i, j, ds):
        return min(high(i, j), min(h + abs(i - u) + abs(j - v) for u, v, h in ds))

    boundary = [
        (i, j, ext(i, j, seeds))
        for i in range(n + 1)
        for j in range(n + 1)
        if min(i, n - i, j, n - j) == 0
    ]
    core = {(i, j): ext(i, j, boundary) for i in range(n + 1) for j in range(n + 1)}
    require(all(core[i, j] == h for i, j, h in boundary))
    for (i, j), v in core.items():
        require(1 <= v < r and (v - a - i - j) % 2 == 0)
        if i:
            require(abs(core[i - 1, j] - v) == 1)
        if j:
            require(abs(core[i, j - 1] - v) == 1)


def surface_limit(M, b, c):
    x = M.x
    r = M.r

    def phi(k):
        A = lambda a: (x ** (k * a) + x ** (k * (r - a))) / (k * (1 - x ** (r * k)))
        sech = lambda p: 2 * x ** (k * p) / (1 + x ** (2 * k * p))
        return (
            (A(1) - A(2)) * sech(1)
            - 2 * (A(0.5) + A((b + c) / 2)) * sech(0.5)
            + A(b)
            + A(c)
            + 2 * A(1)
        )

    return math.exp(sum(phi(k) for k in range(1, 55)))


def open_power(M, b, c, N, y=0):
    paths = lambda a: [w for w in words(M.r, N, a) if w[-1] == a]
    A = M.row(0.5 + y * 1j, paths(c), paths(b), True)
    At = transpose(A, True)
    v = [[1] for i in At]
    for _ in range(20):
        u = mm(At, mm(A, v))
        R = sum(abs(x[0]) ** 2 for x in u) ** 0.5
        v = [[x[0] / R] for x in u]
    return R


def coldcheck(r):
    M = Model(r, 0.25)
    if TABLES:
        print("Surface check at p=.25, double-row norm estimates by power iteration")
        print("b c | B_bc | N=4 N=6 N=8 | N=8 y=.131 | TV(square 10,path 24)")
    for b in M.H:
        for c in adj(r, b):
            target = surface_limit(M, b, c)
            near(target, surface_limit(M, c, b))
            vals = [open_power(M, b, c, n) for n in (4, 6, 8)]
            valy = open_power(M, b, c, 8, 0.131)
            # Empirical regressions on the indicated finite instances.
            # These tolerance tests are not used to certify a spectral gap.
            require(max(abs(vals[-1] - target), abs(valy - target)) < 2.0e-5)
            sq = physical(M, b, c, 10, 0.368)[0]
            dist = tv(sq, pathvec(M, b, c, 24))
            require(dist < 0.001)
            if TABLES:
                print(
                    b,
                    c,
                    "|",
                    f"{target:.10f}",
                    "|",
                    *(f"{v:.10f}" for v in vals),
                    "|",
                    f"{valy:.10f}",
                    "|",
                    f"{dist:.6g}",
                )


def stripcheck():
    # The logarithmic Green kernel is on a vertical strip of width 1.
    for y in (0.0, 0.01, 0.2, 0.9, 2.7):
        for edge in (-0.5, 0.5):
            near(abs(cmath.tan(pi * (edge + 1j * y) / 2)), 1.0, 1.0e-13)
        if y:
            z = 1j * y
            modulus = abs(cmath.tan(pi * z / 2))
            near(modulus, math.tanh(pi * y / 2), 1.0e-13)
            g = -math.log(modulus)
            v = math.exp(-pi * y)
            near(g, math.log1p(v) - math.log1p(-v), 1.0e-13)
            require(g > 0)
            if y >= 0.9:
                require(2 * v - 1.0e-14 <= g <= 3 * v)


def correlation_check(model):
    """Half-period Green sum and the paired isotropic product."""
    a = model.p ** (model.r / 4)
    near(a, math.exp(-pi * model.L / 2))
    # Pair the terms j and -1-j at y=L/2. Use the reciprocal cosh to
    # avoid loss of precision in the logarithm at large j.
    log_q = 0.0
    product_q = 1.0
    for j in range(1, 17):
        u = 1 / math.cosh(pi * (j - 0.5) * model.L)
        log_q -= 2 * (math.log1p(u) - math.log1p(-u))
        w = a ** (2 * j - 1)
        product_q *= ((1 - w) / (1 + w)) ** 4
    near(math.exp(log_q), product_q)


def scale_check():
    # Cold powers at the upper endpoint s=1/10 dominate x^(1/4).
    depth = Fraction(1, 40)
    require(Fraction(1, 2) - depth > Fraction(1, 4))
    require((1 - Fraction(1, 10)) / 2 - 2 * depth > Fraction(1, 4))
    # Exercise dyadic rounding, including an empty list, and every possible
    # good/bad record on these lists. No probabilities are sampled.
    for size, b0 in product((1, 2, 7, 16, 63, 128, 257), (2, 3, 8)):
        radii = []
        b = b0
        while b * b <= size * size:
            radii.append(b)
            b *= 2
        if not radii:
            require(b0 > size)
            continue
        require(size < 2 * radii[-1] <= 2 * size)
        for b in radii:
            K = size // (32 * b)
            if K:
                require(size <= 64 * b * K)
            for k in range(1, K + 1):
                outer = 16 * (1 << (k.bit_length() - 1)) * b
                require(outer in radii and 8*k*b <= outer <= 16*k*b <= size // 2)
        for good in product((False, True), repeat=len(radii)):
            hits = [b for b, ok in zip(radii, good) if ok]
            stop = max(hits, default=0)
            for a in range(size + 1):
                wanted = 2 * a + 2
                threshold = next((b for b in radii if b >= wanted), None)
                if threshold is None:
                    require(4 * (a + 1) > size)
                else:
                    require(threshold <= max(b0, 4 * a + 4))
                    require((stop < threshold) == all(b < wanted for b in hits))


def ising_check(model):
    """Compare the bond calculation with transfer in the original Ising spins."""
    ratio = (model.s(1.5) / model.s(0.5)).real
    near(math.sin(3 * pi / 8) / math.sin(pi / 8), 1 + math.sqrt(2))
    require(ratio > 1 + math.sqrt(2))
    for a, b, c, d in ((1, 2, 2, 1), (2, 1, 1, 2), (3, 2, 2, 3), (2, 3, 3, 2)):
        near(model.W(0.5, a, b, c, d) / model.W(0.5, a, b, 4 - c, 4 - d), ratio)
    beta = math.log(ratio) / 2
    dual = math.atanh(math.exp(-2 * beta))
    c, s = math.cosh(beta), math.sinh(beta)
    d, l = math.cosh(2 * dual), math.sinh(2 * dual)
    gamma = 2 * (beta - dual)
    near(2 * c * s * l, 1)
    require(gamma > 0 and (d - 1) * c**2 < 0.5)
    require(c * s * (d - 1) < l * (c**2 + s**2) / 2)
    for n in (1, 2, 3):
        h = n + 1
        N = 2 * h
        B, E = eye(2 * N), eye(2 * N)
        for i in range(N):
            B[i][i] = B[N + i][N + i] = c
            B[i][N + i] = B[N + i][i] = s
            if i + 1 < N:
                E[i + 1][i + 1] = E[N + i][N + i] = d
                E[i + 1][N + i] = E[N + i][i + 1] = -l
        M = mm(B, mm(E, B))
        K, D = [row[:N] for row in M[:N]], [row[N:] for row in M[:N]]
        matcheck(mm(D, transpose(D)), lin(1, mm(K, K), -1, eye(N)))
        for i, j in product(range(N), repeat=2):
            edge = c**2 * (i == 0) + s**2 * (i == N - 1)
            diag = math.cosh(gamma) + 1 - (d - 1) * edge
            near(K[i][j], diag * (i == j) - (abs(i - j) == 1) / 2)
            diag = c * s * (2 * d - (d - 1) * (i in (0, N - 1)))
            off = c**2 * (i == j + 1) + s**2 * (j == i + 1)
            near(D[i][j], diag * (i == j) - l * off)
        power = eye(2 * N)
        for _ in range(h):
            power = mm(power, M)

        def columns(mixed):
            # Index a column by the set of disagreeing vertical bonds.
            spins = {}
            for row in product((-1, 1), repeat=N - 1):
                w = (-1,) + row + (1 if mixed else -1,)
                key = sum(1 << i for i in range(N) if w[i] != w[i + 1])
                spins[key] = row
            require((1 << h if mixed else 0) in spins)

            def half(key):
                return 0.5 * (N - 2 * bin(key).count("1"))

            def transfer(i, j):
                bonds = sum(a * b for a, b in zip(spins[i], spins[j]))
                return math.exp(beta * (half(i) + half(j) + bonds))

            T = [[transfer(i, j) for j in spins] for i in spins]
            # Propagate all possible single-reversal end columns at once.
            ends = [1 << i for i in range(N)] if mixed else [0]
            v = [[int(i == end) for end in ends] for i in spins]
            for _ in range(h):
                v = mm(T, v)
            return spins, v

        even, minus = columns(False)
        odd, walls = columns(True)
        # Verify A_j T^h o = T^h A((K_h + D_h^T)e_j) o for every j.
        change = [[power[i][j] + power[j][N + i] for j in range(N)] for i in range(N)]
        expected = dict(zip(even, (row[0] for row in minus)))
        scale = max(expected.values())
        for i, row in zip(odd, mm(walls, change)):
            sign = 1
            for j, val in enumerate(row):
                near(val / scale, sign * expected[i ^ (1 << j)] / scale)
                if i & (1 << j):
                    sign *= -1
        # Zero-based bond h joins coordinates 0 and 1.
        require(odd[1 << h] == (-1,) * h + (1,) * (h - 1))
        diff = sum(
            (row[n + 1] - row[n - 1]) * v[h]**2 for row, v in zip(odd.values(), walls)
        )
        require(diff > 0, (model.p, n, "Ising spin difference"))


def main():
    stripcheck()
    scale_check()
    matching_check()
    print("PASS exact matching products, ordered minors and two-height inequalities")
    for p in (0.011, 0.25):
        ising_check(Model(4, p))
    print("PASS Ising bonds, column transfer and propagated reversal")
    for b, c in ((1, 2), (2, 1)):
        for m in (0, 2, 12, 26):
            require(hist(3, b, c, m, 351) == Counter({(b, 0): 1}))
        single_tail_check(3, b, c)
    print("PASS 3 forced checkerboard paths")
    for r in (4, 5, 6, 7):
        M = Model(r, 0.011)
        correlation_check(M)
        M.local()
        M.folded()
        print(
            "PASS",
            r,
            "sweeps, phase, braid, cup, periodic and reflected closure, pinned cylinder",
        )
        pathcheck(M)
        conecheck(r)
        print(
            "PASS",
            r,
            "cup dimensions, exact paths, single late steps, diagonal energy, parity, reflection, stabilization, ordered minors, frame extension",
        )
        squares(M)
        coldcheck(r)
        print(
            "PASS",
            r,
            "independent square contractions, crossing gauge, path tail, cold and surface diagnostics",
        )
    print(
        "PASS finite checks only. Analytic bounds and infinite-volume claims require the proof."
    )


if __name__ == "__main__":
    main()
