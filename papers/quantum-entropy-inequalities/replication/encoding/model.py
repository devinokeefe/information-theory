"""Finite groups, binary fields and the affine encoder, using only Python integers."""

from itertools import product


def check(condition, detail):
    if not condition:
        raise AssertionError(detail)


def poly_mod(a, b):
    """Polynomial remainder over GF(2), coefficients in increasing bit order."""
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def poly_gcd(a, b):
    while b:
        a, b = b, poly_mod(a, b)
    return a


def irreducible(f):
    """Exclude every irreducible divisor of degree at most deg(f)/2."""
    n = f.bit_length() - 1
    x = 2
    for i in range(1, n + 1):
        squared = sum(1 << (2*k) for k in range(n) if (x >> k) & 1)
        x = poly_mod(squared, f)
        if i <= n // 2 and poly_gcd(x ^ 2, f) != 1:
            return False
    return x == 2


class Field:
    def __init__(self, n):
        self.n = n
        self.size = 1 << n
        self.modulus = self.size | {8: 0x1b, 15: 3, 24: 0x1b, 118: 0x65}[n]
        check(irreducible(self.modulus), ("reducible field polynomial", n))
        self.mul = self.shift_mul
        if n <= 15:
            self._build_tables()

    def shift_mul(self, a, b):
        if a < b:
            a, b = b, a
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a >= self.size:
                a ^= self.modulus
        return c

    def _build_tables(self):
        for g in range(2, self.size):
            logs = [-1] * self.size
            powers = []
            x = 1
            while logs[x] == -1:
                logs[x] = len(powers)
                powers.append(x)
                x = self.shift_mul(x, g)
            if len(powers) == self.size - 1 and x == 1:
                self.logs = logs
                self.powers = powers * 2
                self.mul = self.table_mul
                return
        raise AssertionError("no multiplicative generator")

    def table_mul(self, a, b):
        return self.powers[self.logs[a] + self.logs[b]] if a and b else 0

    def power(self, a, b):
        c = 1
        while b:
            if b & 1:
                c = self.mul(c, a)
            a = self.mul(a, a)
            b >>= 1
        return c

    def inv(self, x):
        check(x != 0, "division by zero")
        y = self.power(x, self.size - 2)
        check(self.mul(x, y) == 1, "field inverse")
        return y


def total(word):
    y = 0
    for value in word.values():
        y ^= value
    return y


def adjust(word, v, delta):
    """Add delta at position v. An absent value means zero."""
    new = word.get(v, 0) ^ delta
    if new:
        word[v] = new
    else:
        word.pop(v, None)


def word_b(word_a, t):
    word = word_a.copy()
    adjust(word, t, 1)
    return word


class Model:
    def __init__(self, j, reverse=False):
        self.j = j
        self.p = (1 << j) + 1
        self.L = 2*j*self.p**2 + 1
        self.mod = (3*self.p,)*j + (self.L,)
        self.m = (3*self.p)**j * self.L
        self.r = self.p**j
        self.field = Field(self.m.bit_length())
        self.q = self.field.size
        check(self.m < self.q <= 2*self.m, "field size")
        self.reverse = reverse
        self.zero = (0,) * (j+1)
        if j <= 3:
            self.S = tuple(self.lift(a) for a in product(range(self.p), repeat=j))
            check(len(self.S) == self.r, "S size")

    def add(self, a, b):
        return tuple((x+y) % n for x, y, n in zip(a, b, self.mod))

    def sub(self, a, b):
        return tuple((x-y) % n for x, y, n in zip(a, b, self.mod))

    def pi(self, point):
        return tuple(x % self.p for x in point[:-1])

    def lift(self, a):
        v = tuple(x % self.p for x in a)
        return v + (sum(x*x for x in v),)

    def in_s(self, v):
        return v == self.lift(v[:-1])

    def group(self):
        return product(*(range(n) for n in self.mod))

    def label(self, point):
        rank = 0
        for v, n in zip(point, self.mod):
            rank = rank*n + v
        return self.q-1-rank if self.reverse else rank+1

    def point(self, label):
        rank = self.q-1-label if self.reverse else label-1
        check(0 <= rank < self.m, "label outside the image")
        v = []
        for n in reversed(self.mod):
            rank, a = divmod(rank, n)
            v.append(a)
        return tuple(reversed(v))

    def center(self, v, u):
        offset = self.lift(a-b for a, b in zip(v[:-1], u))
        return self.sub(v, offset)

    def seed(self, t, s):
        c, d = self.sub(t, s), self.add(t, s)
        return self.pi(c), c, d

    def from_ud(self, u, d):
        half = (self.p+1)//2
        s = self.lift(half*(a-b) for a, b in zip(self.pi(d), u))
        t = self.sub(d, s)
        c = self.sub(t, s)
        check(self.pi(c) == u, "modular seed inversion")
        return t, s, c

    def outside(self, word, d):
        return {v: x for v, x in word.items() if not self.in_s(self.sub(d, v))}

    def terms(self, word, u, c):
        """Map each active label to its exponential coefficient."""
        result = {}
        xc = self.label(c)
        for v, x in word.items():
            factor = self.label(self.center(v, u)) ^ xc
            if factor and x:
                a = self.label(v)
                result[a] = result.get(a, 0) ^ self.field.mul(factor, x)
        return {a: b for a, b in result.items() if b}

    def moments(self, word, u, c, beta, count=None):
        if count is None:
            count = self.r-1
        check(1 <= count <= self.r-1, "number of moments")
        mul = self.field.mul
        y = [0] * count
        y[0] = mul(beta, self.label(c))
        for v, x in word.items():
            coeff = mul(x, self.label(self.center(v, u)) ^ self.label(c))
            if coeff:
                base = self.label(v)
                for k in range(count):
                    y[k] ^= coeff
                    coeff = mul(coeff, base)
        return tuple(y)

    def encode(self, word, t, s, beta, count=None):
        u, c, d = self.seed(t, s)
        return (u, self.moments(word, u, c, beta, count)), (d, self.outside(word, d))

    def from_word_c(self, word, encoded_c, beta):
        """Recover c from (A,C) or (B,C) using only the zeroth moment."""
        u, y = encoded_c
        numerator = y[0]
        for v, x in word.items():
            numerator ^= self.field.mul(self.label(self.center(v, u)), x)
        denominator = beta ^ total(word)
        return self.point(self.field.mul(numerator, self.field.inv(denominator)))

    def decode(self, encoded_c, encoded_d, beta):
        """Decode complete C and D. The D payload stores only nonzero visible entries."""
        u, y = encoded_c
        d, visible = encoded_d
        t, s, c = self.from_ud(u, d)
        inside = [self.sub(d, v) for v in self.S]
        check(t in inside and len(set(inside)) == self.r, "hidden coordinates")
        check(set(inside).isdisjoint(visible), "D payload overlap")
        check(self.center(t, u) == c, "distinguished coordinate")
        inside.remove(t)
        known = self.moments(visible, u, c, beta)
        rhs = [a ^ b for a, b in zip(y, known)]
        nodes = [self.label(v) for v in inside]
        coeffs = recover_moments(self.field, nodes, rhs)
        word = visible.copy()
        for v, coeff in zip(inside, coeffs):
            scale = self.label(self.center(v, u)) ^ self.label(c)
            check(scale != 0, "unexpected zero column")
            adjust(word, v, self.field.mul(coeff, self.field.inv(scale)))
        adjust(word, t, total(word))
        return word, t, s


def recover_moments(field, nodes, rhs):
    """Invert a Vandermonde moment system by polynomial division and evaluation."""
    check(len(set(nodes)) == len(nodes) == len(rhs), "Vandermonde nodes")
    mul = field.mul
    poly = [1]
    for x in nodes:
        extended = [0] + poly
        for i, coeff in enumerate(poly):
            extended[i] ^= mul(x, coeff)
        poly = extended
    result = []
    for x in nodes:
        # The Lagrange numerator is poly/(X+x). Read coefficients in reverse.
        q = 0
        numerator = 0
        denominator = 0
        for i in range(len(nodes)-1, -1, -1):
            q = poly[i+1] ^ mul(x, q)
            numerator ^= mul(rhs[i], q)
            denominator = mul(denominator, x) ^ q
        check(poly[0] == mul(x, q), "nonzero polynomial remainder")
        result.append(mul(numerator, field.inv(denominator)))
    return result
