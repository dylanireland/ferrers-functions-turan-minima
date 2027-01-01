# Second check for the paper "The minima of the normalized Turan expression of Ferrers functions". No code of verify.py.
# The Ferrers functions of real degree nu and order -mu are computed from their series with at least 64 digits:
#     P_nu(x) = ((1-x)/(1+x))^(mu/2) 2F1(nu+1, -nu; mu+1; (1-x)/2)     (the factor 1/Gamma(mu+1) cancels in T).
# Then T = 1 - P_{nu-1} P_{nu+1} / P_nu^2 is minimized between two zeros, and the statements and formulas of the paper
# are compared with difference quotients in nu. Python 3.8 or later, no packages. The last line is CONFIRMED or an error.
import json
import math
import os
import random
from decimal import Decimal, getcontext
from fractions import Fraction


def digits(number):
    "sets the precision of all following calculations"
    global TINY, GOLD
    getcontext().prec = number
    TINY = Decimal(10) ** (4 - number)
    GOLD = (Decimal(5).sqrt() - 1) / 2


digits(64)


def need(condition, text):
    if not condition:
        raise SystemExit('ERROR: ' + text)


def series(nu, mu, z):
    total = term = Decimal(1)
    i = 0
    while True:
        term = term * (nu + 1 + i) * (i - nu) * z / ((mu + 1 + i) * (i + 1))
        total += term
        i += 1
        if i > nu + 1 and abs(term) < TINY * (1 - z):
            return total


def turan(nu, mu, x):
    z = (1 - x) / 2
    return 1 - series(nu - 1, mu, z) * series(nu + 1, mu, z) / series(nu, mu, z) ** 2


def largest_zeros(nu, mu, number):
    "the largest zeros of P_nu in (-1,1), by a walk from 1 to the left in small steps of the angle"
    step = math.pi / (11 * float(nu) + 11)
    angle, old, sign, found = 0.0, Decimal(1), True, []
    while len(found) < number:
        angle += step
        need(angle < math.pi, 'too few zeros')
        new = Decimal(math.cos(angle))
        now = series(nu, mu, (1 - new) / 2) > 0
        if now != sign:
            left, right = new, old
            for _ in range(28):                 # the zeros are only used as brackets
                middle = (left + right) / 2
                if (series(nu, mu, (1 - middle) / 2) > 0) == now:
                    left = middle
                else:
                    right = middle
            found.append((left + right) / 2)
        old, sign = new, now
    return found


def minimum(nu, mu, j):
    "minimum point and minimum of T between the zeros number j+1 and j (golden section)"
    zeros = largest_zeros(nu, mu, j + 1)
    width = zeros[j - 1] - zeros[j]
    left, right = zeros[j] + width / 1000, zeros[j - 1] - width / 1000
    c, d = right - GOLD * (right - left), left + GOLD * (right - left)
    tc, td = turan(nu, mu, c), turan(nu, mu, d)
    for _ in range(88):
        if tc < td:
            right, d, td = d, c, tc
            c = right - GOLD * (right - left)
            tc = turan(nu, mu, c)
        else:
            left, c, tc = c, d, td
            d = left + GOLD * (right - left)
            td = turan(nu, mu, d)
    a = (left + right) / 2
    return a, turan(nu, mu, a)


def integral(nu, mu, a):
    "the integral of P_nu^2 from a to 1 divided by P_nu(a)^2, double exponential rule in (1-x)/2"
    end, order = float((1 - a) / 2), float(mu)
    norm = series(nu, mu, (1 - a) / 2)
    total, h = 0.0, 1 / 24
    for i in range(-96, 97):
        q = math.pi / 2 * math.sinh(i * h)
        y = 1 / (1 + math.exp(-2 * q))
        weight = math.pi * math.cosh(i * h) * y * (1 - y)
        if weight > 1e-25 and y > 0:
            f = float(series(nu, mu, Decimal(end * y)) / norm)
            total += weight * (y * (1 - end) / (1 - end * y)) ** order * f * f
    return 2 * end * h * total


def examples():
    "the formulas of the introduction for the Legendre polynomials P_2 and P_3"
    for x in (Decimal('0.1'), Decimal('-0.37'), Decimal('0.9')):
        need(abs(turan(Decimal(2), Decimal(0), x) - (1 - x ** 4) / (1 - 3 * x * x) ** 2) < Decimal('1e-30'), 'T for P_2')
        need(abs(turan(Decimal(3), Decimal(0), x)
                 - (1 - x * x) * (3 + 5 * x ** 4) / (4 * x * x * (3 - 5 * x * x) ** 2)) < Decimal('1e-30'), 'T for P_3')
    a, d = minimum(Decimal(3), Decimal(0), 1)
    y = a * a
    need(abs(5 * y ** 3 + 15 * y * y - 45 * y + 9) < Decimal('1e-15'), 'minimum point for P_3')
    print('P_3: minimum point %.6f, minimum %.6f' % (a, d))


def one_case(mu, nu, j):
    "all formulas at one point; returns the sign pattern and the largest relative error"
    mu, nu, h = Decimal(mu), Decimal(nu), Decimal('1e-6')
    a, d = minimum(nu, mu, j)
    (al, dl), (ar, dr) = minimum(nu - h, mu, j), minimum(nu + h, mu, j)
    da, dd = float((ar - al) / (2 * h)), float((dr - dl) / (2 * h))
    a, d, m, n = float(a), float(d), float(mu) + 0.5, float(nu) + 0.5
    om, s = n * n - m * m, 1 - a * a
    beta = om * d
    phi = (beta + m * m) / (beta + m)
    I = integral(nu, mu, Decimal(a))
    E = 2 * om * phi * I - a * (m * m - phi * phi)
    H = (s - 2 * a * phi * I) * a * (1 - phi) + (beta + m) * I
    first, second = -2 * n * a * E / om ** 2, 2 * n * s * H / (beta * (beta + 2 * m - 1))
    need(E > 0 and da > 0, 'signs')
    need(dd * a < 0 or abs(a) < 1e-6, 'sign of the derivative of the minimum')
    error = max(abs(first - dd) / (abs(dd) + 1e-9), abs(second - da) / da)
    if m > 1 and a > 0:                         # the lower bound for I of Section 4
        lam = n * n - 0.25
        k = 4 * lam - 3
        Z = 1 + (beta + m) / (a * a * (m - 1) * (m + phi))
        W0 = 2 * om + 2 * (m - 1) + k * (a * Z) ** 2
        B = a * ((k * Z / lam - 1) * (n * n - phi / 2) + phi * (1.5 - phi))
        need(I > s * B / (phi * W0) and 2 * a * Z * B > W0, 'lower bound for the integral')
    return a, d, dd, error


def cases():
    random.seed(20261224)
    fixed = [('0', '3.4', 1), ('0', '3.1', 2), ('0', '5.7', 2), ('0.3', '4.1', 1), ('0.3', '3.0', 2), ('0.5', '4.7', 2),
             ('0.6', '3.3', 1), ('0.6', '9.2', 3), ('1', '2.2', 1), ('7', '10.6', 3), ('2', '6.5', 2), ('2', '6.5', 3),
             ('5', '9.9', 1), ('5', '7.2', 1), ('12', '20.4', 2), ('30', '90.5', 1), ('60', '75.3', 3)]
    drawn = []
    for _ in range(8):
        mu = round(12 * random.random() ** 2, 2)
        j = random.randint(1, 3)
        drawn.append((str(mu), str(round(mu + j + 0.2 + 7 * random.random(), 2)), j))
    worst, left, right = 0.0, 0, 0
    for mu, nu, j in fixed + drawn:
        a, d, dd, error = one_case(mu, nu, j)
        worst = max(worst, error)
        left, right = left + (a < 0), right + (a > 0)
    need(worst < 1e-6, 'formula and difference quotient differ')
    print('%d cases with a < 0, %d with a > 0: signs right, formulas (2.8) and (5.1) agree with difference quotients, '
          'largest relative error %.0e' % (left, right, worst))


def sharp():
    "a case in which the bound for the integral has to be good"
    digits(170)
    mu, nu = Decimal(200), Decimal(1000)
    a, d = minimum(nu, mu, 1)
    m, om = mu + Decimal('0.5'), (nu - mu) * (nu + mu + 1)
    beta = om * d
    phi = (beta + m * m) / (beta + m)
    quotient = float(2 * om * phi * Decimal(integral(nu, mu, a)) / (a * (m * m - phi * phi)))
    need(1 < quotient < 1.2, 'the sharp case')
    print('mu = 200, nu = 1000, j = 1: the integral is %.3f times as large as necessary' % quotient)
    digits(64)


def inequality():
    "2 a Z B > W_0 in exact arithmetic for random rational m > 1, a in (0,1), beta > 0 with n > m + 1"
    done, smallest = 0, None
    while done < 20000:
        m = 1 + Fraction(random.randint(1, 5000), random.choice((7, 90, 1100)))
        a = Fraction(random.randint(1, 1008), 1009)
        beta = Fraction(random.randint(1, 10 ** random.randint(1, 7)), random.choice((1, 13, 170)))
        phi = (beta + m * m) / (beta + m)
        nn = (beta + m * m - phi * phi * a * a) / (1 - a * a)
        if nn <= (m + 1) ** 2:
            continue
        lam, om = nn - Fraction(1, 4), nn - m * m
        Z = 1 + (beta + m) / (a * a * (m - 1) * (m + phi))
        k = 4 * lam - 3
        W0 = 2 * om + 2 * (m - 1) + k * (a * Z) ** 2
        B = a * ((k * Z / lam - 1) * (nn - phi / 2) + phi * (Fraction(3, 2) - phi))
        need(2 * a * Z * B > W0, 'inequality (4.2)')
        quotient = 2 * a * Z * B / W0
        smallest = quotient if smallest is None else min(smallest, quotient)
        done += 1
    print('%d random cases of inequality (4.2), smallest quotient of the two sides 1 + %.1e' % (done, smallest - 1))


def figure():
    "the points of Figure 1"
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'curves.json')
    with open(path) as f:
        data = json.load(f)
    mu, tested = Decimal(data['mu']), 0
    for key, points in data['curves'].items():
        j = int(key)
        top = [i for i, q in enumerate(points) if Decimal(str(q[0])) == mu + 2 * j]
        need(len(top) == 1 and points[top[0]][1:] == [0, 1], 'the highest point of a curve')
        for i in range(1, len(points)):
            (_, a0, d0), (_, a1, d1) = points[i - 1], points[i]
            need(a1 > a0 and (d1 > d0 if i <= top[0] else d1 < d0), 'Figure 1 is not monotone')
        for nu, a, d in points[2::8]:
            aa, dd = minimum(Decimal(str(nu)), mu, j)
            need(abs(float(aa) - a) < 6e-5 and abs(float(dd) - d) < 6e-5, 'point of Figure 1')
            tested += 1
    print('Figure 1: %d points computed again' % tested)


def question():
    "the question at the end of the paper, for N = nu - mu that is not an integer: the minimum grows with mu in all tests"
    orders, rows = [Decimal(q) for q in ('0', '0.2', '0.5', '1', '2.5', '6', '15', '40')], 0
    for N in (Decimal(q) for q in ('1.3', '1.7', '2.4', '3.5', '4.6', '6.3')):
        for j in range(1, int(N) + 1):
            row = [minimum(mu + N, mu, j)[1] for mu in orders]
            need(all(y > x + Decimal('1e-9') for x, y in zip(row, row[1:])), 'the question of Section 6')
            rows += 1
    print('The question of Section 6, no proof: %d pairs (N, j), %d orders each, the minimum grows in all'
          % (rows, len(orders)))


if __name__ == '__main__':
    examples()
    cases()
    sharp()
    inequality()
    figure()
    question()
    print('CONFIRMED')
