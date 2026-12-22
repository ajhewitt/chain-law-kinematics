"""Checks for "Nothing stands alone: quantum kinematics from sequences of answers" (A. Hewitt, 2026).

All arithmetic is exact (fractions.Fraction). The script checks lemmas, formulas and examples, mostly
on random data; it does not test the proofs, and no proof depends on it. Numbers refer to the paper.

A scalar is a list of 1, 2, 4 or 8 rational numbers: a rational number, an element of Q(i), a rational
quaternion or a rational octonion. Vectors have their scalars on the right and a form with positive
weights. Projections of any rank are matrices over Q(i).

A  Sequences of answers over Q(i) (Sections 2, 3 and 6).
     A1  what is given, (2.1);
     A2  the chain law (1);
     A3  what a no leaves, (3.1);
     A4  Corollary 6, and that a question can make a difference where both answers are possible;
     A5  the bound in Section 6 on what asking changes.
B  Questions without order (Lemma 9).
     B1  commuting projections have no order, and neither spoils an answer to the other;
     B2  where two projections do not commute, an answer is spoiled;
     B3  S_R inside S_Q gives no order.
C  Excursions over Q, Q(i) and the rational quaternions (Theorem 3).
     C1  every scalar but 0 is, up to a positive factor, the amplitude of an excursion of two noes;
     C2  amplitudes multiply, the exchanged pair has the conjugate one, and (4.1);
     C3  the table of Theorem 3.
D  Excursions in the plane over the rational octonions (Theorem 3).
     D1  two noes in coordinates;
     D2  the excursion of the proof turns every pair round.
E  Partners and qubits (Propositions 4 and 5, Remark 10).
     E1  the partner in the proof of Proposition 4, and that there is none in two dimensions;
     E2  Proposition 5(b), for a qubit beside another system and for five reflections on C^4;
     E3  the dimension of the space that the products of these reflections span;
     E4  Proposition 5(c);
     E5  probabilities that are possible for pairs of states and not for a qubit with a partner.
F  The source of the chain law (Section 6), for a maximally entangled vector of C^3 x C^3.
     F1  a sequence here leaves what the partners elsewhere leave in the reverse order;
     F2  the four probabilities at the end of that paragraph.
G  The examples of Section 7 and of Theorem 2(b).
     G1  without (1);
     G2  without (2);
     G3  pairs of states with random numbers obey the chain law.

Run:  python3 -I -B kinematics_check.py            (all checks must pass)
      python3 -I -B kinematics_check.py --mutate   (every altered claim must be detected)
Standard library only.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
results, claims = [], []
rng = random.Random(20261222)


def check(name, cond):
    results.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name)


def altered(name, holds):
    """An altered claim must fail. It is reported at the end, with --mutate."""
    claims.append((name, bool(holds)))


# ------------------------------------------------------------------ scalars: lists of 1, 2, 4 or 8 rationals
def conj(a): return [a[0]] + [-x for x in a[1:]]
def add(a, b): return [x + y for x, y in zip(a, b)]
def sub(a, b): return [x - y for x, y in zip(a, b)]
def scale(a, r): return [x * r for x in a]


def mul(a, b):
    """The Cayley-Dickson product."""
    if len(a) == 1:
        return [a[0] * b[0]]
    h = len(a) // 2
    p1, p2, q1, q2 = a[:h], a[h:], b[:h], b[h:]
    return sub(mul(p1, q1), mul(conj(q2), p2)) + add(mul(q2, p1), mul(p2, conj(q1)))


def norm(a): return sum((x * x for x in a), Fr(0))
def inv(a): return scale(conj(a), 1 / norm(a))
def zero(a): return all(x == 0 for x in a)
def one(d): return [Fr(1)] + [Fr(0)] * (d - 1)
def nul(d): return [Fr(0)] * d
def rand(d, k=2): return [Fr(rng.randint(-k, k)) for _ in range(d)]


def rand_nonzero(d, k=2):
    while True:
        x = rand(d, k)
        if not zero(x):
            return x


# ------------------------------------------------------------------ vectors: scalars on the right, weights g > 0
def inner(u, v, g):
    t = nul(len(u[0]))
    for x, y, r in zip(u, v, g):
        t = add(t, scale(mul(conj(x), y), r))
    return t


def square(v, g): return inner(v, v, g)[0]
def vanishes(v): return all(zero(x) for x in v)


def rand_vector(n, d):
    while True:
        v = [rand(d) for _ in range(n)]
        if not vanishes(v):
            return v


def yes(b, v, g):
    """What the yes to the state of b leaves of v, not normalized."""
    r = scale(inner(b, v, g), 1 / square(b, g))
    return [mul(x, r) for x in b]


def no(b, v, g): return [sub(x, y) for x, y in zip(v, yes(b, v, g))]


def after(w, v, g):
    """What a sequence of pairs (state, answer) leaves of v."""
    for b, answer in w:
        v = yes(b, v, g) if answer else no(b, v, g)
    return v


def prob(w, e, g): return square(after(w, e, g), g) / square(e, g)
def p(x, y, g): return norm(inner(x, y, g)) / (square(x, g) * square(y, g))
def same_ray(u, v, g): return not vanishes(u) and not vanishes(v) and p(u, v, g) == 1


# ------------------------------------------------------------------ matrices over Q(i); a column is a matrix
def c(a, b=0): return (Fr(a), Fr(b))
def c_add(x, y): return (x[0] + y[0], x[1] + y[1])
def c_mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def c_conj(x): return (x[0], -x[1])


def m_mul(a, b):
    out = []
    for r in a:
        row = []
        for j in range(len(b[0])):
            s = c(0)
            for k, x in enumerate(r):
                if x != (0, 0):
                    s = c_add(s, c_mul(x, b[k][j]))
            row.append(s)
        out.append(row)
    return out


def combine(terms):
    """The sum of r times m over the pairs (r, m) with r rational."""
    rows, cols = len(terms[0][1]), len(terms[0][1][0])
    return [[(sum(r * m[i][j][0] for r, m in terms), sum(r * m[i][j][1] for r, m in terms))
             for j in range(cols)] for i in range(rows)]


def dagger(a): return [[c_conj(a[j][i]) for j in range(len(a))] for i in range(len(a[0]))]
def transpose(a): return [list(r) for r in zip(*a)]
def unit_matrix(n): return [[c(int(i == j)) for j in range(n)] for i in range(n)]
def neg(a): return combine([(1, unit_matrix(len(a))), (-1, a)])          # the projection of the opposite answer
def kron(a, b): return [[c_mul(x, y) for x in ra for y in rb] for ra in a for rb in b]
def sq(v): return sum(x[0][0] ** 2 + x[0][1] ** 2 for x in v)
def basis_vector(i, n): return [[c(int(i == j))] for j in range(n)]


def column(n):
    while True:
        v = [[c(rng.randint(-2, 2), rng.randint(-2, 2))] for _ in range(n)]
        if sq(v):
            return v


def projection(v): return combine([(1 / sq(v), m_mul(v, dagger(v)))])


def lead(answers, v):
    for a in answers:
        v = m_mul(a, v)
    return v


def on_ray(v, w):
    z = m_mul(dagger(v), w)[0][0]
    return sq(w) > 0 and z[0] ** 2 + z[1] ** 2 == sq(v) * sq(w)


def rank(a):
    a, r = [row[:] for row in a], 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][j] != (0, 0)), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        x = a[r][j]
        n = x[0] ** 2 + x[1] ** 2
        a[r] = [c_mul((x[0] / n, -x[1] / n), z) for z in a[r]]
        for k in range(len(a)):
            if k != r and a[k][j] != (0, 0):
                f = (-a[k][j][0], -a[k][j][1])
                a[k] = [c_add(z, c_mul(f, y)) for z, y in zip(a[k], a[r])]
        r += 1
    return r


# ------------------------------------------------------------------ A: sequences of answers
def part_a(samples=300):
    def setting(longest=3):
        n = rng.choice((3, 4))
        g = [Fr(rng.randint(1, 3)) for _ in range(n)]
        w = [(rand_vector(n, 2), rng.random() < 0.5) for _ in range(rng.randint(0, longest))]
        return n, g, rand_vector(n, 2), w

    a1 = True
    for _ in range(samples):
        n, g, e, w = setting()
        b = rand_vector(n, 2)
        a1 &= prob(w + [(b, True)], e, g) + prob(w + [(b, False)], e, g) == prob(w, e, g)
        a1 &= prob(w + [(b, True), (b, False)], e, g) == 0 == prob(w + [(b, False), (b, True)], e, g)
    check(f"A1 (2.1): one of two answers, and the same answer when put again, {samples} sequences", a1)

    a2, every_answer, m = True, True, 0
    while m < samples:
        n, g, e, w = setting()
        b, r = rand_vector(n, 2), rand_vector(n, 2)
        y = no(b, r, g)                                   # y excludes b, so b is never followed by y
        if vanishes(y):
            continue
        a2 &= prob(w + [(b, True), (y, True)], e, g) == 0
        a2 &= prob(w + [(b, False), (y, True)], e, g) == prob(w + [(y, True)], e, g)
        every_answer &= prob(w + [(b, False), (r, True)], e, g) == prob(w + [(r, True)], e, g)
        m += 1
    check(f"A2 (1): the chain law, {samples} sequences", a2)
    altered("(1) for an answer that can follow both answers", every_answer)

    a3, every_state, m = True, True, 0
    while m < samples:
        n, g, x, _ = setting()
        b, r = rand_vector(n, 2), rand_vector(n, 2)
        z, y = no(b, x, g), no(b, r, g)
        if vanishes(z) or vanishes(y):
            continue
        a3 &= p(x, z, g) == 1 - p(x, b, g) and p(z, b, g) == 0 and p(x, y, g) == p(x, z, g) * p(z, y, g)
        every_state &= p(x, r, g) == p(x, z, g) * p(z, r, g)
        m += 1
    check(f"A3 (3.1): what a no leaves, {samples} states", a3)
    altered("(3.1) for a state y that does not exclude b", every_state)

    a4, a5, additive, smaller, changed, m = True, True, True, True, 0, 0
    while m < samples:
        n, g, e, u = setting(2)
        y, f = rand_vector(n, 2), after(u, e, g)
        h = no(y, rand_vector(n, 2), g)                   # h excludes the later answer y
        if vanishes(f) or vanishes(h) or zero(inner(h, f, g)):
            continue
        z = no(h, f, g)                                   # the no to z leaves of f a multiple of h
        if vanishes(z):
            continue
        v, r = [(y, True)], rand_vector(n, 2)
        a4 &= prob(u + [(z, False)], e, g) > 0 == prob(u + [(z, False)] + v, e, g)
        a4 &= prob(u + [(z, True)] + v, e, g) == prob(u + v, e, g)
        both = [prob(u + [(r, answer)] + v, e, g) for answer in (True, False)]
        additive &= sum(both) == prob(u + v, e, g)
        difference = sum(both) - prob(u + v, e, g)
        a5 &= difference ** 2 <= 4 * both[0] * both[1]
        smaller &= difference ** 2 <= both[0] * both[1]
        changed += min(both) > 0 and sum(both) != prob(u + v, e, g)
        m += 1
    check(f"A4 Corollary 6: an answer that could not have been otherwise makes no difference, {samples} cases", a4)
    check(f"A4 where both answers are possible a question can make a difference, {changed} of {samples} cases",
          changed > samples // 2)
    check(f"A5 asking changes P(uv) by at most 2 sqrt(P(uQv) P(uQ'v)), {samples} cases", a5)
    altered("P(uQv) + P(uQ'v) = P(uv) for every question", additive)
    altered("the bound on what asking changes without the factor 2", smaller)


# ------------------------------------------------------------------ B: questions without order
def part_b(samples=60):
    b1 = True
    for _ in range(samples):
        basis = []
        while len(basis) < 4:                             # an orthogonal basis of C^4
            v = column(4)
            for b in basis:
                v = m_mul(neg(projection(b)), v)
            if sq(v):
                basis.append(v)
        q = combine([(1, projection(basis[0])), (1, projection(basis[1]))])
        r = combine([(1, projection(basis[0])), (1, projection(basis[2]))])
        x, v = column(4), projection(column(4))
        for a, b in itertools.product((q, neg(q)), (r, neg(r))):
            b1 &= sq(lead([a, b, v], x)) == sq(lead([b, a, v], x))
            b1 &= sq(lead([a, b, neg(a)], x)) == 0 == sq(lead([b, a, neg(b)], x))
    check(f"B1 Lemma 9(a): commuting projections have no order, and neither spoils the other, {samples} pairs", b1)

    b2, no_order, m = True, True, 0
    while m < samples:
        q, r = projection(column(3)), projection(column(3))
        if m_mul(q, r) == m_mul(r, q):
            continue
        x, v = column(3), projection(column(3))
        b2 &= any(sq(lead([a, b, neg(a)], x)) > 0 for a, b in ((q, r), (neg(q), r), (r, q), (neg(r), q)))
        no_order &= sq(lead([q, r, v], x)) == sq(lead([r, q, v], x))
        m += 1
    check(f"B2 Lemma 9(a): where they do not commute an answer is spoiled, {samples} pairs", b2)
    altered("projections that do not commute have no order", no_order)

    b3, m = True, 0
    while m < samples:
        q = neg(projection(column(4)))
        y = m_mul(q, column(4))
        if not sq(y):
            continue
        r = projection(y)                                 # r lies in the range of q
        x, v = column(4), projection(column(4))
        for a, b in itertools.product((q, neg(q)), (r, neg(r))):
            b3 &= sq(lead([a, b, v], x)) == sq(lead([b, a, v], x))
        m += 1
    check(f"B3 Lemma 9(b): S_R inside S_Q gives no order, {samples} pairs", b3)


# ------------------------------------------------------------------ C: excursions, associative scalars
def part_c(d, name, samples=150):
    g = [Fr(1), Fr(2), Fr(3)]
    i, o = one(d), nul(d)
    a, b, far = [i, o, o], [o, i, o], [o, o, i]           # far is the state c of the paper

    def excluding(k):
        """The state between a and b that excludes a + bk."""
        return b if zero(k) else no([i, k, o], a, g)

    def go(noes, v):
        for y in noes:
            v = no(y, v, g)
        return v

    def amplitude(noes):
        r = go(noes, a)
        if not (zero(r[1]) and zero(r[2])):
            raise ValueError("not an excursion")
        return r[0]

    c1 = c2 = equal = swapped = b_turns = True
    differ = turned = m = 0
    while m < samples:
        mu = rand_nonzero(d, 3)
        kappa = scale(sub(mu, i), g[0] / g[1])
        ratio = mul(amplitude([excluding(kappa), excluding(i), b]), inv(mu))
        c1 &= ratio[0] > 0 and zero(ratio[1:])
        k1, k2 = rand(d), rand(d)
        pair, exchanged = [excluding(k1), excluding(k2), b], [excluding(k2), excluding(k1), b]
        other = [excluding(rand(d)) for _ in range(rng.randint(1, 4))] + [b]
        if vanishes(go(pair, a)) or vanishes(go(other, a)):
            continue
        lam, s = amplitude(pair), [i, o, rand_nonzero(d)]
        c2 &= amplitude(exchanged) == conj(lam) and go(pair, far) == far
        c2 &= amplitude(other + pair) == mul(lam, amplitude(other))
        c2 &= same_ray(go(pair, s), [i, o, mul(s[2], inv(lam))], g)
        c2 &= same_ray(go(pair, s), go(exchanged, s), g) == zero(lam[1:])
        equal &= amplitude(exchanged) == lam
        swapped &= amplitude(other + pair) == mul(amplitude(other), lam)
        b_turns &= same_ray(go([b] + pair, s), go(exchanged + [b], s), g)
        m += 1
        if zero(lam[1:]):
            continue
        differ += 1
        if d == 2:
            turned += same_ray(go(other + pair, s), go(exchanged + other, s), g)
        if d == 4:
            while True:                                   # mu = lam nu - nu lam, as in the proof
                nu = rand_nonzero(4)
                mu = sub(mul(lam, nu), mul(nu, lam))
                if not zero(mu):
                    break
            turn = [excluding(scale(sub(mu, i), g[0] / g[1])), excluding(i), b]
            turned += mul(lam, mu) == mul(mu, conj(lam)) and same_ray(go(turn + pair, s), go(exchanged + turn, s), g)
    check(f"C1 {name}: every number but 0 is an amplitude, up to a positive factor, {samples} numbers", c1)
    check(f"C2 {name}: products, the conjugate for the exchanged pair, and (4.1), {samples} pairs", c2)
    if d == 1:
        check(f"C3 {name}: two noes exchanged lead to the same states, {samples} pairs", differ == 0)
    if d == 2:
        check(f"C3 {name}: {differ} of {samples} pairs differ from the exchanged ones, and no excursion tried "
              "turns one round", differ > samples // 3 and turned == 0)
        altered("C: the exchanged pair has the same amplitude", equal)
    if d == 4:
        check(f"C3 {name}: {differ} of {samples} pairs differ from the exchanged ones, and the excursion of the "
              "proof turns each round", differ > samples // 3 and turned == differ)
        altered("H: the amplitude of L followed by N taken as lambda(L) lambda(N)", swapped)
        altered("H: the no to b turns every pair round", b_turns)


# ------------------------------------------------------------------ D: the octonion plane, points as idempotents
def jordan(a, b):
    s = [[nul(8) for _ in range(3)] for _ in range(3)]
    for i, k in itertools.product(range(3), repeat=2):
        t = nul(8)
        for j in range(3):
            t = add(t, add(mul(a[i][j], b[j][k]), mul(b[i][j], a[j][k])))
        s[i][k] = scale(t, Fr(1, 2))
    return s


def trace(a): return sum((a[i][i][0] for i in range(3)), Fr(0))


def trace_product(a, b):
    return sum((mul(a[i][k], b[k][i])[0] for i in range(3) for k in range(3)), Fr(0))


def excluded_by(a, b):
    """The point that two different points a and b exclude."""
    s, ta, tb, t = jordan(a, b), trace(a), trace(b), trace_product(a, b)
    out = [[None] * 3 for _ in range(3)]
    for i, k in itertools.product(range(3), repeat=2):
        x = sub(s[i][k], scale(add(scale(b[i][k], ta), scale(a[i][k], tb)), Fr(1, 2)))
        out[i][k] = add(x, scale(one(8), (ta * tb - t) / 2)) if i == k else x
    n = trace(out)
    return [[scale(x, 1 / n) for x in row] for row in out]


def point(s, t):
    """The point (s, t); the lines are t = sm + n and s = k."""
    v = [one(8), s, t]
    n = sum(norm(x) for x in v)
    return [[scale(mul(conj(v[i]), v[k]), 1 / n) for k in range(3)] for i in range(3)]


def part_d(samples=12):
    i, o = one(8), nul(8)
    a = point(o, o)
    b = [[i if j == k == 1 else o for k in range(3)] for j in range(3)]

    def excluding(k):
        """The point between a and b that excludes (k, 0)."""
        return b if zero(k) else point(scale(inv(conj(k)), -1), o)

    def go(noes, s):
        for y in noes:
            if trace_product(s, y) != 0:
                s = excluded_by(excluded_by(s, y), y)
        return s

    d1 = d2 = True
    differ = outside = m = 0
    while m < samples:
        k1, k2 = rand(8, 1), rand(8, 1)
        if zero(k2) or zero(add(i, mul(k1, conj(k2)))):
            continue
        h, h2 = mul(k1, conj(k2)), mul(conj(k2), k1)
        im, im2 = [Fr(0)] + h[1:], [Fr(0)] + h2[1:]
        q = sub(mul(im, im2), mul(im2, im))               # pure, and orthogonal to both imaginary parts
        if zero(q):
            continue
        pair, exchanged = [excluding(k1), excluding(k2), b], [excluding(k2), excluding(k1), b]
        turn = [excluding(sub(inv(q), i)), excluding(i), b]
        t = rand_nonzero(8, 1)
        s, w = point(o, t), inv(add(i, h))
        u = mul(conj(k2), w)
        t1 = scale(t, 1 + norm(k1))
        t2 = scale(mul(k2, mul(u, t1)), (1 + norm(k2)) / norm(k2))
        d1 &= go(pair, s) == point(o, t2) and go(pair, a) == a == go(turn, a)
        outside += mul(k2, mul(u, t)) != scale(mul(w, t), norm(k2))
        d2 &= go(turn + pair, s) == go(exchanged + turn, s)
        differ += go(pair, s) != go(exchanged, s)
        m += 1
    check(f"D1 O: two noes in coordinates, {samples} pairs, {outside} of them outside a quaternion algebra", d1)
    check(f"D2 O: {differ} of {samples} pairs differ from the exchanged ones, and the excursion of the proof turns "
          "each round", d2 and differ > samples // 3)
    altered("O: a pair and the exchanged one lead to the same states", differ == 0)


# ------------------------------------------------------------------ E: partners and qubits
def sphere(d):
    """A rational point of the unit sphere in d dimensions."""
    t = [Fr(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(d - 1)]
    s = sum(x * x for x in t)
    return [2 * x / (1 + s) for x in t] + [(1 - s) / (1 + s)]


def partners(q, r, x):
    """Are the questions of q and r partners that agree in the state of x?"""
    y, n = m_mul(q, x), m_mul(neg(q), x)
    return (q != r and m_mul(q, r) == m_mul(r, q) and min(sq(y), sq(n)) > 0
            and min(sq(m_mul(r, x)), sq(m_mul(neg(r), x))) > 0
            and sq(m_mul(neg(r), y)) == 0 == sq(m_mul(r, n)))


def part_e(samples=150):
    e1, m = True, 0
    while m < samples:
        r, x = projection(column(3)), column(3)
        big = rng.random() < 0.5                          # the answer is a plane or a ray
        q = neg(r) if big else r
        t, s = m_mul(q, x), m_mul(neg(q), x)
        if not sq(t) or not sq(s):
            continue
        e1 &= partners(q, projection(t) if big else neg(projection(s)), x)
        m += 1
    check(f"E1 Proposition 4: an open question has the partner of the proof, {samples} questions", e1)
    commuting = m = 0
    while m < samples:
        q, r = projection(column(2)), projection(column(2))
        if q == r or q == neg(r):
            continue
        commuting += m_mul(q, r) == m_mul(r, q)
        m += 1
    check(f"E1 in two dimensions different questions are never without order, {samples} pairs", commuting == 0)

    i2, i4 = unit_matrix(2), unit_matrix(4)
    x, y, z = [[c(0), c(1)], [c(1), c(0)]], [[c(0), c(0, -1)], [c(0, 1), c(0)]], [[c(1), c(0)], [c(0), c(-1)]]
    three = [kron(x, i2), kron(y, i2), kron(z, i2)]
    five = [kron(x, i2), kron(y, i2), kron(z, x), kron(z, y), kron(z, z)]
    opposite = True
    for reflections, name, dimension in ((three, "a qubit beside another system", 4), (five, "five reflections", 16)):
        e2 = True
        for _ in range(40):
            n1, n2 = sphere(len(reflections)), sphere(len(reflections))
            s1, s2 = combine(list(zip(n1, reflections))), combine(list(zip(n2, reflections)))
            q, r = combine([(Fr(1, 2), i4), (Fr(1, 2), s1)]), combine([(Fr(1, 2), i4), (Fr(1, 2), s2)])
            dot = sum(u * v for u, v in zip(n1, n2))
            number, v = (1 + dot) / 2, m_mul(q, column(4))
            e2 &= m_mul(q, q) == q and m_mul(m_mul(q, r), q) == combine([(number, q)])
            e2 &= combine([(1, m_mul(s1, s2)), (1, m_mul(s2, s1))]) == combine([(2 * dot, i4)])
            e2 &= sq(m_mul(r, v)) == number * sq(v)
            opposite &= sq(m_mul(r, v)) == (1 - dot) / 2 * sq(v)
        check(f"E2 Proposition 5(b), {name}: p = (1 + n.m)/2, 40 pairs", e2)
        products = [lead(chosen, i4) for k in range(len(reflections) + 1)
                    for chosen in itertools.combinations(reflections, k)]
        e3 = rank([[entry for row in a for entry in row] for a in products])
        check(f"E3 {name}: the products span a space of dimension {dimension}", e3 == dimension)
    altered("Proposition 5(b) with p = (1 - n.m)/2", opposite)

    e4, m = True, 0
    while m < samples:
        y, e = column(2), column(2)
        y_star, e_star = m_mul(neg(projection(y)), column(2)), m_mul(neg(projection(e)), column(2))
        if not sq(y_star) or not sq(e_star):
            continue
        r = Fr(rng.randint(1, 5), rng.randint(1, 5))
        state = combine([(1, kron(y, e)), (r, kron(y_star, e_star))])
        e4 &= partners(kron(projection(y), i2), kron(i2, projection(e)), state)
        m += 1
    check(f"E4 Proposition 5(c): a question elsewhere is a partner of every question of the qubit, {samples} pairs", e4)
    t = 2 * Fr(1, 20) - 1
    check("E5 three questions with p = 1/20 for each two: no unit vectors, as the determinant is negative",
          1 + 2 * t ** 3 - 3 * t ** 2 < 0)


# ------------------------------------------------------------------ F: the source of the chain law
def part_f(samples=40):
    i3 = unit_matrix(3)
    e = [[c(int(i == j))] for i in range(3) for j in range(3)]

    def here(a): return kron(a, i3)
    def elsewhere(a): return kron(i3, transpose(a))       # the partner of a

    def answer():
        a = projection(column(3))
        return a if rng.random() < 0.5 else neg(a)

    f1 = f2 = same_order = True
    m = 0
    while m < samples:
        w = [answer() for _ in range(rng.randint(1, 3))]
        q = neg(projection(column(3)))
        y = m_mul(q, column(3))
        if not sq(y):
            continue
        r = projection(y)                                 # the no to q is never followed by r
        for a in w:
            f1 &= sq(lead([here(a), elsewhere(neg(a))], e)) == 0 == sq(lead([here(neg(a)), elsewhere(a)], e))
        there = [elsewhere(a) for a in reversed(w)]
        w_here = [here(a) for a in w]
        f1 &= lead(w_here, e) == lead(there, e)
        same_order &= lead(w_here, e) == lead(there[::-1], e)
        f2 &= sq(lead([here(neg(q)), here(r)], e)) == 0 == sq(lead([elsewhere(r), elsewhere(neg(q))], e))
        four = [sq(lead(s, e)) for s in (w_here + [here(q), here(r)], [elsewhere(r), elsewhere(q)] + there,
                                         [elsewhere(r)] + there, w_here + [here(r)])]
        f2 &= len(set(four)) == 1
        m += 1
    check(f"F1 a sequence here leaves what the partners elsewhere leave in the reverse order, {samples} sequences", f1)
    check(f"F2 P(wQR) = P(R~Q~w~) = P(R~w~) = P(wR), {samples} sequences", f2)
    altered("a sequence here leaves what the partners elsewhere leave in the same order", same_order)


# ------------------------------------------------------------------ G: the examples
def part_g(samples=80):
    e1, e2, e3 = (basis_vector(i, 3) for i in range(3))
    omega = (Fr(3, 5), Fr(4, 5))
    phase = [[c(1), c(0), c(0)], [c(0), omega, c(0)], [c(0), c(0), c(1)]]
    yes3, no3 = projection(e3), m_mul(phase, neg(projection(e3)))      # the no to e3 also multiplies e2 by omega
    yes2, no2 = projection(e2), neg(projection(e2))
    g1 = True
    for _ in range(samples):
        x, v = column(3), projection(column(3))
        g1 &= sq(m_mul(yes3, x)) + sq(m_mul(no3, x)) == sq(x)
        g1 &= sq(lead([no3, yes3], x)) == 0 == sq(lead([yes3, no3], x))
        for a, b in itertools.product((yes3, no3), (yes2, no2)):
            g1 &= sq(lead([a, b, v], x)) == sq(lead([b, a, v], x))
    x, d = combine([(1, e2), (1, e3)]), combine([(1, e1), (1, e2)])
    g1 &= on_ray(m_mul(no3, x), e2) and on_ray(m_mul(yes3, x), e3)
    check(f"G1 without (1): the given holds, and the questions of e2 and e3 are partners, {samples} states", g1)
    never = all(sq(lead([yes3, projection(d)], column(3))) == 0 for _ in range(samples))
    before, later = sq(m_mul(projection(d), d)) / sq(d), sq(lead([no3, projection(d)], d)) / sq(d)
    z = c_add(c(1), omega)
    check("G1 without (1): the probability of e1 + e2 falls from 1 to |1 + omega|^2 / 4 = 4/5",
          never and before == 1 and later == (z[0] ** 2 + z[1] ** 2) / 4 == Fr(4, 5))
    altered("the chain law for the changed question of e3", never and before == later)

    def mixed(w): return (sq(lead(w, e1)) + sq(lead(w, e2))) / 2

    g2, m = True, 0
    while m < samples:
        w = [projection(column(3)) for _ in range(rng.randint(0, 2))]
        b = projection(column(3))
        y = m_mul(neg(b), column(3))
        if not sq(y):
            continue
        g2 &= mixed(w + [b, projection(y)]) == 0
        g2 &= mixed(w + [neg(b), projection(y)]) == mixed(w + [projection(y)])
        m += 1
    check(f"G2 without (2): the chain law for a mixed own state, {samples} sequences", g2)

    g3, uses, size = True, 0, 6
    for _ in range(5):                                    # x ^ 1 is the state that x excludes
        table = [[None] * size for _ in range(size)]
        for x, y in itertools.product(range(size), range(0, size, 2)):
            table[x][y] = Fr(int(x == y)) if x // 2 == y // 2 else Fr(rng.randint(1, 19), 20)
            table[x][y + 1] = 1 - table[x][y]

        def pairs(w):
            r, x = Fr(1), 0
            for y in w:
                r, x = r * table[x][y], y
            return r

        words = [w for k in range(3) for w in itertools.product(range(size), repeat=k)]
        for q, r in itertools.product(range(size), repeat=2):
            if all(pairs(w + (q ^ 1, r)) == 0 for w in words):
                g3 &= all(pairs(w + (q, r)) == pairs(w + (r,)) for w in words)
                uses += 1
    check("G3 Theorem 2(b): pairs of states with random numbers obey the chain law, 5 tables", g3 and uses == 5 * size)


part_a()
part_b()
for d, name in ((1, "R"), (2, "C"), (4, "H")):
    part_c(d, name)
part_d()
part_e()
part_f()
part_g()

if MUTATE:
    for name, holds in claims:
        print(("MISSED   " if holds else "detected ") + name)

print()
print(f"{len(results)} checks, {results.count(False)} failed")
missed = sum(holds for _, holds in claims)
if MUTATE:
    print(f"{len(claims)} altered claims, {missed} missed")
sys.exit(1 if not all(results) or (MUTATE and missed) else 0)
