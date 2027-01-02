"""Checks for "Quantum kinematics from sequences of answers" (A. Hewitt, 2026).

All arithmetic is exact (fractions.Fraction). The script checks lemmas, formulas and examples, mostly
on random data; it does not test the proofs, and no proof depends on it. Numbers refer to the paper.

A scalar is a list of 1, 2, 4 or 8 rational numbers: a rational number, an element of Q(i), a rational
quaternion or a rational octonion. Vectors have their scalars on the right and a form with positive
weights. Points of the octonion plane are idempotent matrices. Projections of any rank are matrices
over Q(i). In part C a state is a ray or a point, and everything is computed from the numbers p(x, y)
and from what a no leaves.

A  Sequences of answers over Q(i) (Sections 2, 3 and 8).
     A1  what is given, (2.1);
     A2  assumption (1), and the chain law as in Lemma 7;
     A3  what a no leaves, (3.1);
     A4  Corollary 5, and that a question can make a difference where both answers are possible;
     A5  the bound in Section 8 on what asking changes;
     A6  the square of the length of what a question changes, (8.1);
     A7  the noise remark in Section 8: a noisy question here is an ideal one about here and elsewhere.
B  Questions without order (Lemma 16).
     B1  commuting projections have no order, and neither spoils an answer to the other;
     B2  where two projections do not commute, an answer is spoiled;
     B3  S_R inside S_Q gives no order.
C  What a question changes, over Q, Q(i), the rational quaternions and the rational octonions
   (Sections 4 to 6 and the appendices).
     C1  Lemma 8(e) and (f);
     C2  (4.2) to (4.5);
     C3  Lemma 9: going round multiplies a change by p(u, v);
     C4  Lemma 10: three ways interfere only in pairs, with the formula in its proof;
     C5  Lemma 11: the sum and the opposite of changes are changes;
     C6  (5.3) and (5.4);
     C7  the table of Theorem 2(b), with round trips that begin alike and in one state, as in assumption (2);
     C8  over Q(i), in dimension four: the difference between the two orders is a multiple of J, (6.1), J commutes
         with the round trips of other planes (Lemma 13), and with J the changes give the Born rule (Lemma 14);
     C9  over the quaternions, in dimension four: G_h B_v = B_v' (Appendix B);
     C10 the maps J_w in the proof of Lemma 12: J_w J_u + J_u J_w is a number, and J_w and J_u take the change at one
         state to multiples of one vector over Q(i) and not over the quaternions and the octonions.
D  The octonion plane: the coordinates of the changes give the standard numbers, (B.2).
E  Partners and qubits (Propositions 3 and 4, Remark 17).
     E1  the partner in the proof of Proposition 3, and that there is none in two dimensions;
     E2  any two different questions without order agree in some state;
     E3  Proposition 4(a), for a qubit beside another system and for five reflections on C^4, and the
         dimension of the space that the products of these reflections span;
     E4  Proposition 4(b);
     E5  probabilities that are possible for pairs of states and not for a qubit with a partner;
     E6  the formula for two answers, (7.1), on which the proof of Proposition 4(a) rests.
F  The source of the chain law (Section 8), for a maximally entangled vector of C^3 x C^3.
     F1  a sequence here leaves what the partners elsewhere leave in the reverse order;
     F2  the four probabilities at the end of that argument;
     F3  the step from the own state to a state that an answer here asks for.
G  The examples of Section 9 and of Theorem 2(c).
     G1  without the chain law;
     G2  without a question for every state: a mixed own state; without (a), a qubit beside a register; without
         (b), two qubits side by side;
     G3  pairs of states with random numbers obey (1);
     G4  the three states of (2): the noes keep two states apart, a round trip cannot be exchanged with every other in
         a state that does not exclude b, and the three states at the end of that paragraph;
     G5  Proposition 19, in dimension four: of what use it is in the other arm which way a round trip went, the step
         of the proof from one state to another, and what Section 9 says after it about the quaternions.

Run:  python3 -I -B kinematics_check.py            (all checks must pass)
      python3 -I -B kinematics_check.py --mutate   (every altered claim must be detected)
Standard library only.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr
from math import gcd, lcm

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
    check(f"A2 Lemma 7: the chain law, {samples} sequences", a2)
    altered("the chain law for an answer that can follow both answers", every_answer)

    state_law, m = True, 0
    while m < samples:
        x, r = column(4), column(4)
        y = m_mul(neg(projection(x)), r)
        if not sq(y):
            continue
        q = combine([(1, projection(x)), (1, projection(y))])      # certain in the state x
        w = [a if rng.random() < 0.5 else neg(a) for a in (projection(column(4)) for _ in range(rng.randint(0, 2)))]
        e = column(4)
        state_law &= sq(lead(w + [q, projection(x)], e)) == sq(lead(w + [projection(x)], e))
        m += 1
    check(f"A2 (1): a question whose answer x settles makes no difference before x, {samples} sequences", state_law)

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
    check(f"A4 Corollary 5: an answer that could not have been otherwise makes no difference, {samples} cases", a4)
    check(f"A4 where both answers are possible a question can make a difference, {changed} of {samples} cases",
          changed > samples // 2)
    check(f"A5 asking changes P(uv) by at most 2 sqrt(P(uQv) P(uQ'v)), {samples} cases", a5)
    altered("P(uQv) + P(uQ'v) = P(uv) for every question", additive)
    altered("the bound on what asking changes without the factor 2", smaller)

    a6, odds, m = True, True, 0
    while m < samples:
        x, y = column(4), column(4)
        q = projection(y)
        if m % 2:                                         # an answer that several states can follow
            q = combine([(1, q), (1, projection(m_mul(neg(q), column(4))))])
        t, s = m_mul(q, x), m_mul(neg(q), x)
        if not sq(t) or not sq(s) or m_mul(q, q) != q:
            continue
        yes_p, no_p = sq(t) / sq(x), sq(s) / sq(x)

        def table(u, v):
            z = m_mul(dagger(u), v)[0][0]
            return (z[0] ** 2 + z[1] ** 2) / (sq(u) * sq(v))

        parts = [(Fr(1), x), (-yes_p, t), (-no_p, s)]
        square_length = sum(r1 * r2 * table(u, v) for r1, u in parts for r2, v in parts) / 2
        a6 &= square_length == yes_p * no_p
        odds &= square_length == yes_p
        m += 1
    check(f"A6 (8.1): what a question changes has the squared length P(yes) P(no), {samples} questions", a6)
    altered("(8.1) with the probability of the yes alone", odds)

    a7, i2, turn = True, unit_matrix(2), [[c(0), c(-1)], [c(1), c(0)]]                 # turn takes f to g and g to -f
    pairs = [(Fr(3, 5), Fr(4, 5)), (Fr(5, 13), Fr(12, 13)), (Fr(15, 17), Fr(8, 17)), (Fr(0), Fr(1)), (Fr(1), Fr(0))]
    for _ in range(40):
        one_ray = projection(column(2))
        rays, roots = (one_ray, neg(one_ray)), (rng.choice(pairs), rng.choice(pairs))
        noisy = combine([(r[0] ** 2, ray) for r, ray in zip(roots, rays)])
        root, co_root = (combine([(r[k], ray) for r, ray in zip(roots, rays)]) for k in (0, 1))
        u = combine([(1, kron(root, i2)), (1, kron(co_root, turn))])
        q = m_mul(dagger(u), m_mul(kron(i2, projection(basis_vector(0, 2))), u))
        v = column(2)
        a7 &= m_mul(dagger(u), u) == unit_matrix(4) and m_mul(q, q) == q == dagger(q)
        a7 &= sq(m_mul(q, kron(v, basis_vector(0, 2)))) == m_mul(dagger(v), m_mul(noisy, v))[0][0][0]
    check("A7 Section 8, noise: a noisy question here is an ideal one about here and elsewhere, 40 cases", a7)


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
    check(f"B1 Lemma 16(a): commuting projections have no order, and neither spoils the other, {samples} pairs", b1)

    b2, no_order, m = True, True, 0
    while m < samples:
        q, r = projection(column(3)), projection(column(3))
        if m_mul(q, r) == m_mul(r, q):
            continue
        x, v = column(3), projection(column(3))
        b2 &= any(sq(lead([a, b, neg(a)], x)) > 0 for a, b in ((q, r), (neg(q), r), (r, q), (neg(r), q)))
        no_order &= sq(lead([q, r, v], x)) == sq(lead([r, q, v], x))
        m += 1
    check(f"B2 Lemma 16(a): where they do not commute an answer is spoiled, {samples} pairs", b2)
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
    check(f"B3 Lemma 16(b): S_R inside S_Q gives no order, {samples} pairs", b3)


# ------------------------------------------------------------------ the octonion plane, points as idempotents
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


# ------------------------------------------------------------------ states of the four kinds
def tidy(v):
    """A positive multiple of the vector v with small integers."""
    entries = [x for s in v for x in s]
    m = lcm(*(x.denominator for x in entries))
    k = gcd(*(int(x * m) for x in entries))
    return [scale(s, Fr(m, k)) for s in v]


class Model:
    """What follows from the numbers p(x, y) and from the states x_b that the noes leave. A member of the space S of
    Section 4 is a list of pairs (rational number, state); two members are equal if they agree on random states."""
    def prepare(self): self.tests = [self.state() for _ in range(self.size + 2)]

    def away(self, *states):
        """A random state that excludes the given ones, which exclude one another."""
        while True:
            x = self.state()
            for b in states:
                if self.p(x, b) == 1:
                    break
                x = self.leave(x, b)
            else:
                return x

    def frame(self, k):
        out = []
        for _ in range(k):
            out.append(self.away(*out))
        return out

    def between(self, u, v, *others):
        """A third state of the line through u and v that excludes none of the others."""
        while True:
            x = self.on_line(u, v)
            if 0 < self.p(x, u) < 1 and all(0 < self.p(x, y) < 1 for y in others):
                return x

    def meet(self, x, y, u, v): return self.pole(self.pole(x, y), self.pole(u, v))
    def value(self, f, y): return sum((r * self.p(x, y) for r, x in f), Fr(0))
    def dot(self, f, g): return sum((r * self.value(f, y) for r, y in g), Fr(0)) / 2
    def equal(self, f, g): return all(self.value(f, y) == self.value(g, y) for y in self.tests)

    def no(self, b, f):
        """T_b f"""
        return [(r * (1 - self.p(x, b)), self.leave(x, b)) for r, x in f if self.p(x, b) != 1]

    def change(self, x, c):
        """The change at x with respect to c."""
        f = [(1 / self.p(x, c), x)]
        return minus(f + [(Fr(-1), c)], self.no(c, f))

    def onto(self, v, u, f):
        """The projection on N_v of the member f of N_u; u and v exclude c."""
        if self.p(u, v) in (0, 1):
            return f if self.p(u, v) else []
        return self.no(self.leave(u, v), f)

    def turn(self, a, v, f):
        """B_v f for f in N_a, as in (5.1)."""
        return minus(times(1 / self.p(a, v), self.onto(v, a, f)), f)

    def turn_back(self, a, v, b, g):
        """B_v^* g for g in N_b."""
        return times(1 / self.p(a, v), self.onto(a, v, self.onto(v, b, g)))

    def trip(self, a, v, w, f):
        """The excursion y'z'b' on N_a; v and w are the opposites of y and z."""
        return self.onto(a, w, self.onto(w, v, self.onto(v, a, f)))


def times(r, f): return [(r * s, x) for s, x in f]
def minus(f, g): return f + times(-1, g)


class Rays(Model):
    """The rays of the vectors with n entries, each a scalar with d rational parts."""
    def __init__(self, d, n):
        self.d, self.n, self.g = d, n, [Fr(k) for k in (1, 2, 3, 1)[:n]]
        self.size = n + d * n * (n - 1) // 2              # the dimension of the space S
        self.prepare()

    def p(self, x, y): return p(x, y, self.g)
    def leave(self, x, b): return tidy(no(b, x, self.g))
    def state(self): return tidy(rand_vector(self.n, self.d))

    def on_line(self, u, v):
        r, s = rand_nonzero(self.d), rand_nonzero(self.d)
        return tidy([add(mul(x, r), mul(y, s)) for x, y in zip(u, v)])

    def pole(self, x, y): return self.away(x, self.leave(y, x))      # for n = 3


class Points(Model):
    """The points of the plane over the rational octonions that have coordinates, and what the noes leave of them."""
    def __init__(self):
        self.size = 27
        self.prepare()

    def p(self, x, y): return trace_product(x, y)
    def leave(self, x, b): return x if trace_product(x, b) == 0 else excluded_by(excluded_by(x, b), b)
    def state(self): return point(rand(8, 1), rand(8, 1))
    def on_line(self, u, v): return self.leave(self.state(), excluded_by(u, v))
    def pole(self, x, y): return excluded_by(x, y)


# ------------------------------------------------------------------ C: what a question changes, from the table alone
def part_c(model, name, samples):
    p, leave, between, change, dot = model.p, model.leave, model.between, model.change, model.dot
    c1 = c2 = c3 = c4 = c5 = c6 = c7 = c10 = True
    no_factor = one_way = True
    apart = 0
    differ = failed = 0
    for _ in range(samples):
        c, a, b = model.frame(3)
        x, y, s = between(c, a), between(c, a), between(b, between(c, a))           # s does not exclude b, the pole
        xs, ys = leave(x, s), leave(y, s)
        c1 &= p(x, s) == p(s, x) and (p(x, y) == 1 or p(x, y) + p(x, leave(x, y)) == 1)
        c1 &= p(x, xs) * p(y, ys) * (1 - p(xs, ys)) == p(s, b) * (1 - p(x, y))

        u, w = between(x, b, c), between(between(c, b), a, c)
        nu, nw = change(u, c), change(w, c)
        c2 &= dot(nu, nu) == 1 / p(u, c) - 1
        c2 &= (p(u, w) / (p(u, c) * p(w, c))
               == 1 + 2 * dot(nu, nw) + dot(nu, nu) * dot(nw, nw) * p(leave(u, c), leave(w, c)))
        d = minus(change(x, c), change(y, c))
        c2 &= dot(d, d) == (1 - p(x, y)) / (p(x, c) * p(y, c))
        c2 &= model.equal(model.no(b, nw), change(leave(w, b), c))

        v = between(a, b)
        w = between(a, b, v)
        f = change(between(c, v), c)
        back = model.no(leave(w, v), model.no(leave(v, w), f))
        c3 &= model.equal(back, times(p(v, w), f))
        no_factor &= model.equal(back, f)

        x = between(between(c, a), b, a, c)
        x1, x2 = leave(x, b), leave(x, a)
        c4 &= model.equal(change(x, c), change(x1, c) + change(x2, c))
        one_way &= model.equal(change(x, c), change(x1, c))
        n = minus([(1 / p(x, c), x)], [(1 / p(x2, c), x2), (p(x, a) / p(x, c), a)])
        c4 &= model.equal(model.no(b, n), change(x1, c))
        c4 &= model.equal(model.no(leave(c, x2), model.no(b, n)), times(p(x2, c), n))

        v = between(a, b)
        v_opp = leave(a, v)
        y, z, u = between(c, v), between(c, v), between(v, v_opp)
        u_opp = leave(v, u)
        x1, x2 = model.meet(y, v_opp, c, u), model.meet(z, v_opp, c, u_opp)
        total = leave(model.meet(x1, u_opp, x2, u), v_opp)
        c5 &= model.equal(change(total, c), change(y, c) + change(z, c))
        x = model.meet(x1, u_opp, c, v_opp)
        c5 &= model.equal(change(y, c) + change(leave(leave(x, u), v_opp), c), [])

        v = between(a, b)
        w, z = between(a, b, v), between(a, b, v)
        f, g = change(between(c, a), c), change(between(c, a), c)
        number = p(v, w) / (p(a, v) * p(a, w)) - 1 - (1 / p(a, v) - 1) * (1 / p(a, w) - 1)
        c6 &= (dot(model.turn(a, w, f), model.turn(a, v, g)) + dot(model.turn(a, v, f), model.turn(a, w, g))
               == number * dot(f, g))
        x = between(between(c, a), b, a, c)
        c6 &= model.equal(change(leave(x, a), c), model.turn(a, leave(x, c), change(leave(x, b), c)))

        def trip(v, w, f): return model.trip(a, v, w, f)
        differ += not model.equal(trip(v, w, f), trip(w, v, f))
        failed += not model.equal(trip(v, w, trip(v, z, f)), trip(v, z, trip(v, w, f)))

        def skew(w, f):                                            # B_v^* B_w less its adjoint, a multiple of J_w
            return minus(model.turn_back(a, v, b, model.turn(a, w, f)), model.turn_back(a, w, b, model.turn(a, v, f)))
        jw, jz = skew(w, f), skew(z, f)
        both = skew(w, jz) + skew(z, jw)
        c10 &= dot(jw, f) == 0 and model.equal(both, times(dot(both, f) / dot(f, f), f))
        apart += dot(jw, jz) ** 2 != dot(jw, jw) * dot(jz, jz)
        y1, z1, x = leave(a, v), leave(a, w), between(c, a)        # the same excursion, from what the noes leave
        c7 &= model.equal(change(leave(leave(leave(x, y1), z1), b), c), trip(v, w, change(x, c)))
    check(f"C1 {name}: Lemma 8(e) and (f), {samples} cases", c1)
    check(f"C2 {name}: (4.2) to (4.5), {samples} cases", c2)
    check(f"C3 {name}: Lemma 9, going round, {samples} cases", c3)
    check(f"C4 {name}: Lemma 10, three ways interfere only in pairs, {samples} cases", c4)
    check(f"C5 {name}: Lemma 11, the sum and the opposite of changes, {samples} cases", c5)
    check(f"C6 {name}: (5.3) and (5.4), {samples} cases", c6)
    order, exchange = {"R": (False, True), "C": (True, True), "H": (True, False), "O": (True, False)}[name]
    c7 &= (2 * differ > samples if order else differ == 0) and (failed == 0 if exchange else 2 * failed > samples)
    check(f"C7 {name}: the order of two noes matters in {differ} of {samples} cases, two round trips that begin alike "
          f"cannot be exchanged in {failed}", c7)
    c10 &= apart == 0 if exchange else 2 * apart > samples
    check(f"C10 {name}: Lemma 12, J_w J_u + J_u J_w is a number, and J_w and J_u differ in direction at one state in "
          f"{apart} of {samples} cases", c10)
    if name == "C":
        altered("C: the order of two noes never matters", differ == 0)
    if name == "H":
        altered("Lemma 9 without the factor p(u, v)", no_factor)
        altered("Lemma 10 with one of the two changes alone", one_way)
        altered("H: two round trips can always be exchanged", failed == 0)


def part_c_space(samples=12):
    """In dimension four, over Q(i) and over the rational quaternions."""
    model = Rays(2, 4)
    p, leave, between, change, dot = model.p, model.leave, model.between, model.change, model.dot
    transfer = commutes = born = real_part = True
    m = 0
    while m < samples:
        c, a, b = model.frame(3)
        v = between(a, b)
        w, f = between(a, b, v), change(between(c, a), c)

        def order(f): return minus(model.trip(a, v, w, f), model.trip(a, w, v, f))         # a multiple of J on N_a
        if model.equal(order(f), []):
            continue
        k = -dot(order(order(f)), f) / dot(f, f)
        commutes &= k > 0 and model.equal(order(order(f)), times(-k, f)) and dot(order(f), f) == 0
        s, t = between(a, model.away(c, a)), between(a, model.away(c, a))              # outside the plane of a, b, c
        if p(s, t) == 0:
            continue
        commutes &= model.equal(order(model.trip(a, s, t, f)), model.trip(a, s, t, order(f)))

        d = model.away(c, a)
        g, u = between(b, d), between(a, d)                                        # (6.1)
        part = model.onto(g, d, model.turn(a, u, f))
        transfer &= model.equal(part, model.turn(a, leave(u, leave(d, g)), f))

        x, y = between(c, a), model.state()
        if p(y, c) in (0, 1):
            continue
        g, h = change(x, c), model.onto(a, leave(y, c), change(y, c))
        along, across = dot(g, h), dot(order(g), h)
        born &= p(x, y) == p(x, c) * p(y, c) * ((1 + along) ** 2 + across ** 2 / k)
        real_part &= p(x, y) == p(x, c) * p(y, c) * (1 + along) ** 2
        m += 1
    check(f"C8 C: J, (6.1), and that J commutes with the round trips of other planes, {samples} cases",
          commutes and transfer)
    check(f"C8 C: the changes with J give the Born rule, {samples} cases", born)
    altered("C: the Born rule without the part along J", real_part)

    model, c9 = Rays(4, 4), True
    p, leave, between, g = model.p, model.leave, model.between, model.g
    for _ in range(samples // 2):
        c, a, b, d = model.frame(4)
        v, h, f = between(a, b), between(b, d), model.change(between(c, a), c)
        v_b, h_b = yes(b, v, g), yes(b, h, g)             # z = v + d r is in the span of h and a
        r = mul(inv(inner(h_b, h_b, g)), inner(h_b, v_b, g))
        z = tidy([add(x, y) for x, y in zip(v, yes(d, [mul(x, r) for x in h], g))])
        c9 &= p(leave(z, d), v) == 1 == p(leave(z, a), h)
        c9 &= model.equal(model.turn(b, h, model.turn(a, v, f)), model.turn(a, leave(z, b), f))
    check(f"C9 H: G_h B_v = B_v' for four states that exclude one another, {samples // 2} cases", c9)


# ------------------------------------------------------------------ D: the octonion plane in the coordinates of the changes
def part_d(samples=40):
    def dot(x, y): return sum(r * s for r, s in zip(x, y))
    d1 = no_product = True
    for _ in range(samples):
        al, be, ga, de = (rand(8) for _ in range(4))
        x, y, c = point(conj(al), conj(be)), point(conj(ga), conj(de)), point(nul(8), nul(8))
        left = trace_product(x, y) / (trace_product(x, c) * trace_product(y, c))
        right = 1 + 2 * dot(al, ga) + 2 * dot(be, de) + norm(al) * norm(ga) + norm(be) * norm(de)
        mixed = 2 * dot(mul(be, conj(al)), mul(de, conj(ga)))
        d1 &= left == right + mixed
        no_product &= left == right
    check(f"D1 O: (B.2) gives the standard numbers of the octonion plane, {samples} pairs of points", d1)
    altered("(B.2) without the product of the coordinates", no_product)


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
    check(f"E1 Proposition 3: an open question has the partner of the proof, {samples} questions", e1)
    commuting = m = 0
    while m < samples:
        q, r = projection(column(2)), projection(column(2))
        if q == r or q == neg(r):
            continue
        commuting += m_mul(q, r) == m_mul(r, q)
        m += 1
    check(f"E1 in two dimensions different questions are never without order, {samples} pairs", commuting == 0)

    e2, pairs, everything = True, 0, frozenset(range(4))
    parts = [frozenset(k) for n in (1, 2, 3) for k in itertools.combinations(range(4), n)]
    for one_part, other in itertools.product(parts, repeat=2):
        if other in (one_part, everything - one_part):
            continue
        if not (one_part & other and everything - one_part - other):
            other = everything - other                    # name the answers the other way
        basis = []
        while len(basis) < 4:
            v = column(4)
            for b in basis:
                v = m_mul(neg(projection(b)), v)
            if sq(v):
                basis.append(v)
        q, r = (combine([(1, projection(basis[k])) for k in part]) for part in (one_part, other))
        t, u = basis[min(one_part & other)], basis[min(everything - one_part - other)]
        e2 &= partners(q, r, combine([(1, t), (Fr(rng.randint(1, 5)), u)]))
        pairs += 1
    check(f"E2 Proposition 3: different questions without order agree in some state, {pairs} pairs on C^4", e2)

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
        check(f"E3 Proposition 4(a), {name}: p = (1 + n.m)/2, 40 pairs", e2)
        products = [lead(chosen, i4) for k in range(len(reflections) + 1)
                    for chosen in itertools.combinations(reflections, k)]
        e3 = rank([[entry for row in a for entry in row] for a in products])
        check(f"E3 {name}: the products span a space of dimension {dimension}", e3 == dimension)
    altered("Proposition 4(a) with p = (1 - n.m)/2", opposite)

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
    check(f"E4 Proposition 4(b): a question elsewhere is a partner of every question of the qubit, {samples} pairs", e4)
    t = 2 * Fr(1, 20) - 1
    check("E5 three questions with p = 1/20 for each two: no unit vectors, as the determinant is negative",
          1 + 2 * t ** 3 - 3 * t ** 2 < 0)

    def ray(v, w): return sq(m_mul(projection(w), v)) / sq(v)                       # p(v, w) for two states
    def changes(v, w, x):                    # the product of the changes at v and w that the question x makes, by (4.2)
        a, b = ray(v, x), ray(w, x)
        v_x, w_x = m_mul(neg(projection(x)), v), m_mul(neg(projection(x)), w)
        rest = (1 - a) * (1 - b) * ray(v_x, w_x) if sq(v_x) and sq(w_x) else 0
        return ((ray(v, w) - rest) / (a * b) - 1) / 2
    def answer(rank_wanted):                                                       # a random projection of this rank
        rows = []
        while len(rows) < rank_wanted:
            v = column(4)
            for b in rows:
                v = m_mul(neg(projection(b)), v)
            if sq(v):
                rows.append(v)
        return combine([(1, projection(b)) for b in rows])
    e6, no_sign, m = True, True, 0
    while m < samples:
        z, q, x = answer(rng.randint(1, 3)), answer(rng.randint(1, 3)), column(4)
        t, s, w = m_mul(z, x), m_mul(neg(z), x), m_mul(q, x)
        if not sq(t) or not sq(s) or not sq(w):
            continue
        yes_z, yes_q = sq(t) / sq(x), sq(w) / sq(x)
        left = 2 * yes_z * yes_q * (1 + changes(t, w, x))
        after_yes, after_no = sq(m_mul(q, t)) / sq(x), sq(m_mul(q, s)) / sq(x)
        e6 &= left == yes_q + after_yes - after_no
        no_sign &= left == yes_q + after_yes + after_no
        m += 1
    check(f"E6 (7.1): the product of the changes at xZ and xQ, for answers of rank 1 to 3 on C^4, {samples} cases", e6)
    altered("(7.1) with the no to Z added and not subtracted", no_sign)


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
    f3 = any_question = True
    for _ in range(samples):
        x = projection(column(3))
        y = m_mul(neg(x), column(3))
        q = x if not sq(y) else combine([(1, x), (1, projection(y))])       # certain in x
        r = projection(column(3))
        w = [here(answer()) for _ in range(rng.randint(1, 3))]

        def prob_of(*v): return sq(lead(list(v), e))
        px = prob_of(here(x))
        f3 &= prob_of(here(x), here(neg(q))) == 0 == prob_of(here(neg(q)), here(x))
        f3 &= prob_of(here(q), here(x)) == prob_of(here(x), elsewhere(q))
        f3 &= prob_of(here(q), here(x), elsewhere(x)) == prob_of(here(x), here(q), here(x)) == px
        f3 &= prob_of(*w, here(q), here(x)) == prob_of(*w, here(x))
        any_question &= prob_of(*w, here(r), here(x)) == prob_of(*w, here(x))
    check(f"F1 a sequence here leaves what the partners elsewhere leave in the reverse order, {samples} sequences", f1)
    check(f"F2 P(wQR) = P(R~Q~w~) = P(R~w~) = P(wR), {samples} sequences", f2)
    check(f"F3 from the own state to a state x: P(Q'x) = 0 and P(wQx) = P(wx) if Q is certain in x, {samples} cases", f3)
    altered("a sequence here leaves what the partners elsewhere leave in the same order", same_order)
    altered("P(wQx) = P(wx) for a question Q that x does not settle", any_question)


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
    check(f"G1 without the chain law: the given holds, and the questions of e2 and e3 are partners, {samples} states", g1)
    never = all(sq(lead([yes3, projection(d)], column(3))) == 0 for _ in range(samples))
    before, later = sq(m_mul(projection(d), d)) / sq(d), sq(lead([no3, projection(d)], d)) / sq(d)
    z = c_add(c(1), omega)
    check("G1 without the chain law: the probability of e1 + e2 falls from 1 to |1 + omega|^2 / 4 = 4/5",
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
    check(f"G2 without a question for every state: the chain law for a mixed own state, {samples} sequences", g2)

    size = 6

    def random_table():                                   # x ^ 1 is the state that x excludes
        table = [[None] * size for _ in range(size)]
        for x, y in itertools.product(range(size), range(0, size, 2)):
            table[x][y] = Fr(int(x == y)) if x // 2 == y // 2 else Fr(rng.randint(1, 19), 20)
            table[x][y + 1] = 1 - table[x][y]
        return table

    beside = apart = True                                 # without (a): a register with two values beside a qubit;
    register_a = apart_b = False                          # a question is a pair of "yes", "no" or a state to ask for
    options = ["yes", "no"] + list(range(size))
    questions, opposite_of = list(itertools.product(options, repeat=2)), {"yes": "no", "no": "yes"}

    def no_of(q): return tuple(opposite_of[o] if isinstance(o, str) else o ^ 1 for o in q)

    for _ in range(5):
        table, places = random_table(), list(itertools.product(range(size), range(2)))

        def after_pair(w, x, i):
            r = Fr(1)
            for q in w:
                o = q[i]
                r, x = (r * int(o == "yes"), x) if isinstance(o, str) else (r * table[x][o], o)
            return (r, x) if r else 0

        for q, r in itertools.product(questions, repeat=2):
            if not any(after_pair((no_of(q), r), x, i) for x, i in places):
                beside &= all(after_pair((q, r), x, i) == after_pair((r,), x, i) for x, i in places)
        for one_kind, z in itertools.product(itertools.product(("yes", "no"), repeat=2), range(size)):
            beside &= all(after_pair((one_kind, (z, z)), x, i) == after_pair(((z, z), one_kind), x, i)
                          for x, i in places)
        # a state says which values are possible, and the state of the qubit for each of them
        states = [t for t in itertools.product([None] + list(range(size)), repeat=2) if t != (None, None)]
        certain = {t: {q for q in questions if all(x is None or o in ("yes", x) for o, x in zip(q, t))} for t in states}
        for t in states:
            at_once = tuple("no" if x is None else x for x in t)
            beside &= all((at_once in certain[u]) == (certain[t] <= certain[u]) for u in states)
        register_a |= not any(t != u and certain[t] <= certain[u] for t, u in itertools.product(states, repeat=2))

        # without (b): two qubits side by side; a question is (which qubit, state to ask for)
        tables, asks = (random_table(), random_table()), list(itertools.product(range(2), range(size)))

        def after_two(w, state):
            r, state = Fr(1), list(state)
            for k, z in w:
                r, state[k] = r * tables[k][state[k]][z], z
            return (r, tuple(state)) if r else 0

        two = list(itertools.product(range(size), repeat=2))
        for (k, y), r in itertools.product(asks, repeat=2):
            if not any(after_two(((k, y ^ 1), r), t) for t in two):
                apart &= all(after_two(((k, y), r), t) == after_two((r,), t) for t in two)
        apart &= all(after_two(((0, y), (1, z)), t) == after_two(((1, z), (0, y)), t)
                     for y, z in itertools.product(range(size), repeat=2) for t in two)
        certain = {t: {(k, z) for k, z in asks if tables[k][t[k]][z] == 1} for t in two}
        apart &= not any(t != u and certain[t] <= certain[u] for t, u in itertools.product(two, repeat=2))
        apart_b |= any(all((q in certain[u]) == (u == t) for u in two) for q in asks for t in two)
    check("G2 without (a), a qubit beside a register: the chain law, no order, and (b), 5 tables", beside)
    check("G2 without (b), two qubits side by side: the chain law, no order, and (a), 5 pairs of tables", apart)
    altered("(a) for the qubit beside a register", register_a)
    altered("(b) for the two qubits side by side", apart_b)

    g3, uses = True, 0
    for _ in range(5):
        table = random_table()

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
    check("G3 Theorem 2(c): pairs of states with random numbers obey the chain law, 5 tables", g3 and uses == 5 * size)

    for d, name in ((2, "C"), (4, "H")):
        model = Rays(d, 3)
        p, leave = model.p, model.leave

        def lead_by(x, *states):                          # the noes to the states, one after the other; None if impossible
            for v in states:
                if x is None or p(x, v) == 1:
                    return None
                x = leave(x, v)
            return x

        def on(u, v, *others):                            # a state of the line that is none of the others and excludes none
            while True:
                x = model.on_line(u, v)
                if all(0 < p(x, y) < 1 for y in (u, v) + others):
                    return x

        keep = begins_with_t = never = three = True
        exchanged = trips = 0
        for _ in range(12):
            b = model.state()
            a = model.state()
            if p(a, b) in (0, 1):
                continue
            d_ = leave(a, b)
            pole = model.away(b, d_)                       # excludes the line V through a and b
            t = on(a, b)
            x1 = on(pole, on(a, b, t))                     # not on V
            x2 = on(x1, t)
            for k in range(1, 4):
                row = []
                while len(row) < k:
                    row = [on(a, b) for _ in range(k)]
                    if lead_by(t, *row) is None:
                        row = []
                keep &= p(lead_by(x1, *row), lead_by(x2, *row)) != 1
                begins_with_t &= p(lead_by(x1, t, *row), lead_by(x2, t, *row)) != 1
            y, z = on(a, b, d_), on(a, b, d_)
            if p(y, z) in (0, 1):
                continue
            trip = (y, z, b)
            never &= p(x1, b) not in (0, 1)
            never &= p(lead_by(x1, *trip, b), lead_by(x1, b, *trip)) != 1
            never &= p(lead_by(x1, b, z, b, z, b), lead_by(x1, z, b, b, z, b)) != 1
            x = on(pole, d_)                               # excludes b
            c_ = leave(x, d_)
            three &= p(b, d_) == p(b, c_) == p(c_, d_) == p(x, b) == 0
            r = on(a, b, d_)
            other = (y, r, b)
            if lead_by(a, *other) is None:
                continue
            trips += 1
            exchanged += p(lead_by(x, *trip, *other), lead_by(x, *other, *trip)) == 1
        three &= trips > 5 and exchanged == (trips if name == "C" else 0)
        check(f"G4 {name}: the noes to states of the line V that are possible in t keep x1 and x2 apart", keep)
        check(f"G4 {name}: in a state that does not exclude b the round trip cannot be exchanged with b' or z'b'", never)
        check(f"G4 {name}: the three states that come out, and one round trip exchanged with others in one state in "
              f"{exchanged} of {trips} cases", three)
        if name == "C":
            altered("the noes keep x1 and x2 apart also if they begin with the no to t", begins_with_t)


def part_g_use(samples=12, states=14):
    """Proposition 19: a round trip K in one arm, an answer M to it in the other, and the chance to find x again."""
    for d, name in ((1, "R"), (2, "C"), (4, "H")):
        model = Rays(d, 4)
        p, leave, between, dot = model.p, model.leave, model.between, model.dot

        def led(row, f):                                  # the noes to the states of the row, one after the other
            for v in row:
                f = model.no(v, f)
            return f

        same = formula = half = step = True
        same_in_all = mixed = nothing = 0
        m = 0
        while m < samples:
            a, b, c, e = model.frame(4)
            y, z, r = between(a, b), between(a, b), between(a, b)
            noes = [between(c, e) for _ in range(2 + m % 2)]                       # M has three or four noes
            there, back, plan, reverse_plan = (y, z, b), (z, y, b), noes + [e], noes[::-1] + [e]
            signs = set()
            for _ in range(states):
                x = between(a, c)
                omega = [(Fr(1), x), (-p(x, a), a), (-p(x, c), c)]
                one_way, other_way = led(list(there) + plan, [(Fr(1), x)]), led(list(back) + plan, [(Fr(1), x)])
                both = led(list(back) + reverse_plan, [(Fr(1), x)])
                same &= sum(k for k, _ in one_way) == sum(k for k, _ in other_way) == sum(k for k, _ in both)
                same &= model.value(one_way, x) == model.value(both, x)
                gain = model.value(one_way, x) - model.value(other_way, x)
                product = dot(led(plan, minus(led(there, omega), led(back, omega))), omega)
                formula &= gain == 2 * product
                half &= gain == product
                signs.add((gain > 0) - (gain < 0))
            if signs == {0} and name != "R":              # the order of the noes does not matter in one of the arms
                continue
            m += 1
            nothing += signs == {0}
            same_in_all += signs in ({1}, {-1})
            mixed += signs == {1, -1}
            if name == "R":
                continue

            def skew(row, turned, f): return minus(led(row, f), led(turned, f))
            def j_u(f): return skew(there, back, f)
            def j_w(f): return skew((y, r, b), (r, y, b), f)
            lam = dot(j_u(j_w(omega)) + j_w(j_u(omega)), omega) / (2 * dot(j_u(j_u(omega)), omega))
            def j_rest(f): return minus(j_w(f), times(lam, j_u(f)))
            f, g = omega, j_rest(omega)
            step &= dot(led(plan, j_u(g)), g) * dot(f, f) == -dot(g, g) * dot(led(plan, j_u(f)), f)
        check(f"G5 {name}: KM, K*M and K*M* are equally likely, x is found as often after K*M* as after KM, and the gain "
              f"is given by (9.1), {samples} cases", same and formula)
        if name == "R":
            check(f"G5 R: which way the round trip went makes no difference, {samples} cases", nothing == samples)
        if name == "C":
            check(f"G5 C: what is done in the other arm helps in every state or does harm in every state, {samples} cases",
                  same_in_all == samples and step)
            altered("(9.1) without the factor 2", half)
        if name == "H":
            check(f"G5 H: what is done in the other arm helps in some states and does harm in others, {samples} cases",
                  mixed == samples)
            check(f"G5 H: a round trip turns help into harm, as in the proof, {samples} cases", step)
            altered("H: what is done in the other arm never does harm, or never helps", mixed == 0)

    # the end of Section 9, over the rational quaternions, for unit vectors a, b, c and the amplitudes of round trips
    def amplitude(eta, zeta):                             # of y'z'b' for y = a + b eta and z = a + b zeta
        k = add(mul(conj(zeta), eta), scale(one(4), norm(eta) * norm(zeta)))
        return scale(k, 1 / ((1 + norm(eta)) * (1 + norm(zeta))))

    def found(lam, mu, al, ga):                           # K takes a to a lam, M takes c to c mu, x = a al + c ga
        return norm(add(mul(conj(al), mul(lam, al)), mul(conj(ga), mul(mu, ga)))) / (norm(al) + norm(ga))

    single = turned = after_it = True
    m = 0
    while m < 40:
        lam, mu, al, ga = amplitude(rand_nonzero(4), rand_nonzero(4)), rand_nonzero(4), rand_nonzero(4), rand_nonzero(4)
        im = [Fr(0)] + lam[1:]
        w = [Fr(0)] + rand(4)[1:]
        q = sub(mul(im, w), mul(w, im))                   # it changes its sign with Im lam: q Im lam = - Im lam q
        if zero(q) or zero(mu[1:]):
            continue
        m += 1
        copy = mul(mul(ga, inv(al)), mul(lam, mul(al, inv(ga))))
        u, v = mul(lam, al), mul(copy, ga)                # x is led to a u + c v
        single &= zero(sub(mul(inv(al), u), mul(inv(ga), v)))
        turned &= mul(q, im) == scale(mul(im, q), -1)
        k = amplitude(one(4), inv(sub(q, one(4))))        # y = a + b, z = a (q - 1) + b
        ratio = mul(k, inv(q))
        turned &= ratio[0] > 0 and zero(ratio[1:])
        before = found(lam, mu, al, ga) - found(conj(lam), mu, al, ga)
        al = mul(k, al)
        after_ = found(lam, mu, al, ga) - found(conj(lam), mu, al, ga)
        after_it &= (before > 0) == (after_ < 0) and (before < 0) == (after_ > 0)
    check("G5 H: for a single state there is a round trip in the other arm that brings it back, 40 cases", single)
    check("G5 H: after the round trip with a + b and a(q - 1) + b help is harm and harm is help, 40 cases",
          turned and after_it)


part_a()
part_b()
for d, name in ((1, "R"), (2, "C"), (4, "H")):
    part_c(Rays(d, 3), name, 16)
part_c(Points(), "O", 8)
part_c_space()
part_d()
part_e()
part_f()
part_g()
part_g_use()

if MUTATE:
    for name, holds in claims:
        print(("MISSED   " if holds else "detected ") + name)

print()
print(f"{len(results)} checks, {results.count(False)} failed")
missed = sum(holds for _, holds in claims)
if MUTATE:
    print(f"{len(claims)} altered claims, {missed} missed")
sys.exit(1 if not all(results) or (MUTATE and missed) else 0)
