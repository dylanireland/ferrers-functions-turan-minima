# Checks for the paper "The minima of the normalized Turan expression of Ferrers functions", exact arithmetic only.
# Part 1: every algebraic step of the proofs is an identity between polynomials. All of them are expanded completely.
# Part 2: for nu - mu = N = 2, 3, ... and rational mu the functions are polynomials (up to a common factor). The
#         numbers d_j(mu + N) are compared by Sturm's theorem, so that nothing is rounded: they increase in N up to
#         N = 2j, are 1 there and decrease afterwards; the minimum points increase in N.
# Part 3: the question at the end of the paper, whether the numbers increase in mu for fixed N, tested in the same way.
# Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
from fractions import Fraction as Q

HALF = Q(1, 2)


# ---------------------------------------------------------------- polynomials in several variables
class Poly:
    def __init__(self, terms=None):
        self.t = {k: c for k, c in (terms or {}).items() if c}

    def __add__(self, other):
        out = dict(self.t)
        for k, c in lift(other).t.items():
            out[k] = out.get(k, 0) + c
        return Poly(out)

    def __neg__(self):
        return Poly({k: -c for k, c in self.t.items()})

    def __sub__(self, other):
        return self + (-lift(other))

    def __rsub__(self, other):
        return lift(other) - self

    def __mul__(self, other):
        out = {}
        for k, c in self.t.items():
            for l, d in lift(other).t.items():
                e = dict(k)
                for name, power in l:
                    e[name] = e.get(name, 0) + power
                key = tuple(sorted(e.items()))
                out[key] = out.get(key, 0) + c * d
        return Poly(out)

    __radd__, __rmul__ = __add__, __mul__

    def __pow__(self, power):
        out = lift(1)
        for _ in range(power):
            out = out * self
        return out

    def diff(self, name):
        out = {}
        for k, c in self.t.items():
            e = dict(k)
            power = e.pop(name, 0)
            if power:
                if power > 1:
                    e[name] = power - 1
                key = tuple(sorted(e.items()))
                out[key] = out.get(key, 0) + c * power
        return Poly(out)


def lift(x):
    return x if isinstance(x, Poly) else Poly({(): Q(x)})


def var(names):
    return [Poly({((name, 1),): Q(1)}) for name in names.split()]


count = 0


def zero(p, what):
    global count
    if p.t:
        raise SystemExit('ERROR: not an identity: ' + what)
    count += 1


def identities():
    x, m, n, lam, nu, mu = var('x m n lam nu mu')
    s = 1 - x * x
    # Section 2. omega T, the Riccati equation, the critical points
    rho = var('rho')[0]
    r = rho + HALF * x
    nn, mm = nu + HALF, mu + HALF
    omT = rho * rho + nn * nn * s - mm * mm
    zero((nu - mu) * (nu + mu + 1) - (nn * nn - mm * mm), 'omega = n^2 - m^2')
    zero((nu - mu) * (nu + mu + 1) - (nn * x + rho) * (nn * x - rho) - omT, '(2.3), first part')
    zero((r + nu * x) - (nn * x + rho), 'P_(nu-1)')
    zero(((nu + 1) * x - r) - (nn * x - rho), 'P_(nu+1)')
    # s r' = mu^2 - lam s - r^2 for r = s P'/P, hence s rho'
    srho = mu * mu - nu * (nu + 1) * s - r * r - HALF * s
    zero(srho + omT + x * rho + mm, '(2.3), second part')
    F = (omT + mm) * rho + (omT + mm * mm) * x

    def d(f):                                   # s times the derivative along the equation
        return s * f.diff('x') + f.diff('rho') * srho
    zero(d(omT) + 2 * F, '(2.4), first part')
    zero(d(F) + omT * (omT + 2 * mu) + (2 * rho + 3 * x) * F, '(2.4), second part')
    # at a critical point: beta = omega T, phi = (beta + m^2)/(beta + m), rho = -a phi; a2 = a^2
    a, phi, Z = var('a phi Z')
    a2 = a * a
    beta = phi * phi * a2 + n * n * (1 - a2) - m * m
    om = n * n - m * m
    rel = phi * (beta + m) - (beta + m * m)     # vanishes at a critical point
    zero(om * (1 - a2) - beta - a2 * (m * m - phi * phi), '(2.6), first part')
    zero((m - phi) * (beta + m) - beta * (m - 1) + rel, '(2.7), first part')
    zero((1 - phi) * (beta + m) - m * (1 - m) + rel, '(2.7), second part')
    # the second part of (2.6)
    zero((1 - a2) * (beta + m) * (n * n - phi * phi) - phi * beta * (beta + 2 * m - 1)
         + rel * (beta + m + phi), '(2.6), second part')
    # the case a <= 0: (P g)' = g^2/s - omega P^2 with g = v + mu x P, v = s P'
    P, v, p = var('P v p')
    L0 = lam * s - mu * mu                      # s v' = -L0 P, s P' = v

    def e(f):
        return s * f.diff('x') + f.diff('P') * v - f.diff('v') * L0 * P
    g = v + mu * x * P
    zero(e(P * g) - g * g + (lam - mu * mu - mu) * s * P * P, "(P g)' = g^2/s - omega P^2")
    J = var('J')[0]
    zero(2 * phi * (a * (m - phi) + J) - a * (m * m - phi * phi) - (2 * phi * J - a * (m - phi) ** 2), 'E = 2 phi J - a (m - phi)^2')
    # Section 3. L' = -W P^2
    L = ((p - x) * L0 + x * s) * P * P + s * P * v + (p - x) * v * v
    W = 2 * (lam - mu * mu - mu) + 2 * mu - 1 + 2 * lam * p * x - (4 * lam - 3) * x * x
    zero(e(L) + s * W * P * P, "Lemma 3.1, L' = -W P^2")
    # Section 4. The value of L at the minimum point; lam and mu in terms of n and m
    lm, mu1 = n * n - Q(1, 4), m - HALF
    sa, ra = 1 - a2, HALF * a - a * phi
    B = (p - a) * (n * n - HALF * phi) + a * phi * (Q(3, 2) - phi)
    val = (p - a) * (lm * sa - mu1 * mu1 + ra * ra) + sa * (ra + a)
    zero(phi * val - sa * B - (p - a) * rel, '(4.1)')
    # 2 a Z B - W0 = a^2 Psi(Z) with p = k a Z/lam, k = 4 lam - 3; multiplied by lam
    k = 4 * lm - 3
    lamB = a * ((k * Z - lm) * (n * n - HALF * phi) + lm * phi * (Q(3, 2) - phi))
    W0 = 2 * a2 * (n * n - phi * phi) + 2 * a2 * (m - 1) * (m + phi) * (Z - 1) - 2 + k * a2 * Z * Z
    c2 = k * (lm + HALF - phi)                  # lam times the coefficient of Z^2
    Psi = c2 * Z * Z - 2 * lm * (n * n - 2 * phi + phi * phi) * Z - 2 * lm * (n * n - phi * phi) \
        - 2 * lm * (m - 1) * (m + phi) * (Z - 1)        # lam (Psi - 2/a^2)
    zero(2 * a * Z * lamB - lm * W0 - a2 * Psi - 2 * lm, '2 a Z B - W_0 = a^2 Psi(Z)')
    zero(2 * beta + 2 * m - 2 + 2 * a2 * (n * n - phi * phi) - (2 * om + 2 * m - 2), 'omega = beta + a^2 (n^2 - phi^2)')

    def at1(f):
        return Poly({key: c for key, c in sub1(f).items()})

    def sub1(f):
        out = {}
        for key, c in f.t.items():
            key = tuple((name, q) for name, q in key if name != 'Z')
            out[key] = out.get(key, 0) + c
        return out
    zero(at1(Psi) + 2 * lm - 3 * (phi - HALF), 'Psi(1)')
    zero(at1(Psi.diff('Z')) - lm * (6 * lm - Q(5, 2) - 4 * phi - 2 * phi * phi - 2 * (m - 1) * (m + phi))
         - 6 * (phi - HALF), "Psi'(1)")
    zero(Psi.diff('Z').diff('Z') - 2 * c2, "Psi''")
    # Section 5. The derivative of the minimum point: H = (2 rho I + s)(rho + a) + (beta + m) I, rho = -a phi
    I = var('I')[0]
    H = (sa - 2 * a * phi * I) * (a - a * phi) + (beta + m) * I
    K = beta + m - 2 * a2 * phi * (1 - phi)
    E = 2 * om * phi * I - a * (m * m - phi * phi)
    zero(H - K * I - a * sa * (1 - phi), '(5.1)')
    M = (m * m - phi * phi) * (beta + m) + 2 * phi * (1 - phi) * beta
    zero(2 * om * phi * H - K * E - a * M, '2 omega phi H = K E + a M')
    b = var('b')[0]                             # b = beta, phi (b + m) = b + m^2, multiplied by (b + m)^2
    top = b + m * m
    zero((m * m * (b + m) ** 2 - top * top) * (b + m) + 2 * top * (m - m * m) * b
         - b * b * (m - 1) * ((m + 1) * b + m * (3 * m - 1)), 'the formula for M')


# ---------------------------------------------------------------- polynomials in one variable, lists of coefficients
def add(f, g, c=1):
    out = [Q(0)] * max(len(f), len(g))
    for i, y in enumerate(f):
        out[i] += y
    for i, y in enumerate(g):
        out[i] += c * y
    while out and out[-1] == 0:
        out.pop()
    return out


def mul(f, g):
    out = [Q(0)] * (len(f) + len(g) - 1) if f and g else []
    for i, y in enumerate(f):
        for j, z in enumerate(g):
            out[i + j] += y * z
    return out


def value(f, x):
    out = Q(0)
    for c in reversed(f):
        out = out * x + c
    return out


def sturm(f):
    "Sturm chain; every member is divided by the modulus of its leading coefficient"
    norm = lambda h: [c / abs(h[-1]) for c in h]
    chain = [norm(f), norm([i * c for i, c in enumerate(f)][1:])]
    while len(chain[-1]) > 1:
        a, b = chain[-2][:], chain[-1]
        while len(a) >= len(b):
            c, shift = a[-1] / b[-1], len(a) - len(b)
            for i, y in enumerate(b):
                a[i + shift] -= c * y
            a.pop()
            while a and a[-1] == 0:
                a.pop()
        if not a:
            break
        chain.append(norm([-c for c in a]))
    return chain


def changes(chain, x):
    signs = [y > 0 for y in (value(f, x) for f in chain) if y != 0]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def positive(f, lo, hi):
    "f > 0 on the closed interval [lo, hi]"
    if not (value(f, lo) > 0 and value(f, hi) > 0):
        return False
    chain = sturm(f)
    return changes(chain, lo) == changes(chain, hi)


STEPS = 26


def family(mu, top):
    "R_0, ..., R_top with R_N(1) = 1: P_{mu+N} divided by a factor that depends on mu and x only"
    R = [[Q(1)], [Q(0), Q(1)]]
    for N in range(1, top):
        R.append([c / (2 * mu + N + 1) for c in add(mul([Q(0), 2 * mu + 2 * N + 1], R[N]), R[N - 1], -N)])
    der = lambda g: [i * c for i, c in enumerate(g)][1:]
    for N, y in enumerate(R):                   # (1 - x^2) y'' - (2 mu + 2) x y' + N (N + 2 mu + 1) y = 0, y(1) = 1
        one, two = der(y), der(der(y))
        rest = add(add(mul([Q(1), Q(0), Q(-1)], two), mul([Q(0), 2 * mu + 2], one), -1), y, N * (N + 2 * mu + 1))
        if rest or value(y, Q(1)) != 1:
            raise SystemExit('ERROR: the differential equation')
    return R


def roots(f, number):
    "disjoint intervals with rational ends around the zeros, from the largest one down"
    chain = sturm(f)
    if changes(chain, Q(-1)) - changes(chain, Q(1)) != number or value(f, Q(-1)) == 0:
        raise SystemExit('ERROR: wrong number of zeros')
    found, work = [], [(Q(-1), Q(1))]
    while work:
        lo, hi = work.pop()
        k = changes(chain, lo) - changes(chain, hi)     # zeros in (lo, hi]
        if k == 0:
            continue
        if k == 1:
            for _ in range(STEPS):
                mid = (lo + hi) / 2
                if changes(chain, lo) - changes(chain, mid):
                    hi = mid
                else:
                    lo = mid
            found.append((lo, hi))
            continue
        mid = (lo + hi) / 2
        work += [(lo, mid), (mid, hi)]
    return sorted(found, reverse=True)


def branches(R, N):
    """for j = 1, ..., N-1: (left end, right end, point) with rational numbers. The left and the right end lie next to the
    zeros number j+1 and j, just outside, the point next to the minimum point, inside"""
    f, up = R[N], add(mul(R[N], R[N]), mul(R[N - 1], R[N + 1]), -1)          # T = up / f^2
    der = lambda g: [i * c for i, c in enumerate(g)][1:]
    crit = add(mul(der(up), f), mul(up, der(f)), -2)                          # T' = crit / f^3
    z, out, chain = roots(f, N), [], sturm(crit)
    for (rl, rh), (ll, lh) in zip(z, z[1:]):
        lo, hi = lh, rl
        if changes(chain, lo) - changes(chain, hi) != 1:
            raise SystemExit('ERROR: the minimum point is not the only critical point')
        for _ in range(STEPS):
            mid = (lo + hi) / 2
            if value(crit, mid) * value(f, mid) > 0:
                hi = mid
            else:
                lo = mid
        out.append((ll - Q(1, 2 ** (STEPS + 8)), rh + Q(1, 2 ** (STEPS + 8)), lo, hi))
    return out


def turan(R, N, x):
    return 1 - value(R[N - 1], x) * value(R[N + 1], x) / value(R[N], x) ** 2


def larger(first, second, N, j):
    "is d_j for the first family larger than d_j for the second one? families are pairs (R, branches of R[N])"
    (R, own), (S, other), M = first[:2], second[:2], first[2]
    c = turan(S, N, other[j - 1][2])                        # a value of T, so not below the minimum of the second one
    lo, hi = own[j - 1][:2]
    gap = add([(1 - c) * y for y in mul(R[M], R[M])], mul(R[M - 1], R[M + 1]), -1)
    return positive(gap, lo, hi)                            # T > c on the whole interval of the first one


def table(mu, top):
    "tests Theorem 1.2 for the degrees mu + N, N = 2, ..., top; returns the polynomials and the intervals"
    R = family(mu, top + 1)
    data = {N: branches(R, N) for N in range(2, top + 1)}
    tests = 0
    for N in range(2, top):
        for j in range(1, N):
            up, down = (N, N + 1) if N >= 2 * j else (N + 1, N)
            if not larger((R, data[up], up), (R, data[down]), down, j):
                raise SystemExit('ERROR: mu = %s, N = %d, j = %d' % (mu, N, j))
            if not data[N][j - 1][3] < data[N + 1][j - 1][2]:
                raise SystemExit('ERROR: minimum points, mu = %s, N = %d, j = %d' % (mu, N, j))
            tests += 1
        if N % 2 == 0:
            middle = data[N][N // 2 - 1]
            if not (middle[2] <= 0 <= middle[3] and turan(R, N, Q(0)) == 1):
                raise SystemExit('ERROR: the middle interval')
    return tests, R, data


if __name__ == '__main__':
    identities()
    print('Part 1:', count, 'identities expanded')
    total, families = 0, []
    for mu, top in ((Q(0), 9), (Q(1, 4), 7), (Q(1, 2), 8), (Q(3, 5), 7), (Q(1), 8), (Q(2), 9), (Q(7, 2), 8), (Q(10), 8),
                    (Q(50), 8), (Q(1000), 7)):
        tests, R, data = table(mu, top)
        total += tests
        families.append((R, data))
        if mu in (0, 2):
            print('mu = %s, the smallest value of T between the zeros number j and j + 1 from the right:' % mu)
            for N in data:
                print('  N = %d ' % N, ' '.join('%.4f' % turan(R, N, b[2]) for b in data[N]))
    print('Part 2:', total, 'pairs of neighboring degrees compared')
    total = 0
    for (R, data), (S, more) in zip(families, families[1:]):
        for N in range(3, 8):
            for j in range(1, (N + 1) // 2):                # the other half follows by symmetry
                if not larger((S, more[N], N), (R, data[N]), N, j):
                    raise SystemExit('the answer to the question of Section 6 is no')
                total += 1
    print('Part 3: the question of Section 6, no proof:', total, 'pairs of neighboring orders, the minimum grows in all')
    print('CONFIRMED')
