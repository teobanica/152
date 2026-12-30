"""A 210 array passing all full odd overlap equations but failing a partial one."""
from collections import Counter, defaultdict
from itertools import product

N = 210
primes = (2, 3, 5, 7)


def crt(a):
    return sum(x*(N//p)*pow(N//p, -1, p) for x, p in zip(a, primes)) % N


def rotate(i, j):
    return -j % N, i


# A coefficient is sign * sqrt(2)^power.
coeff = {}
for b in (0, 1):
    for s, t, w in product((-1, 1), repeat=3):
        for x, y, power, sign in ((0, 0, 1, 1), (1, 0, 0, 1), (0, 1, 0, -1)):
            point = crt((x, s, (1-b)*t, w)), crt((y, 0, b*t, 0))
            for _ in range(4):
                val = (sign*s*t, power)
                assert coeff.setdefault(point, val) == val
                point = rotate(*point)
assert len(coeff) == 96
assert all(i*j % N == 0 for i, j in coeff)
assert all(coeff[rotate(i, j)] == coeff[i, j] for i, j in coeff)

# Store the doubled equation formally in zeta^k, reducing only by
# zeta^105 = -1 and sqrt(2)^2 = 2. A zero here is an exact cancellation.
eq = defaultdict(Counter)
for (i, j), (a, p) in coeff.items():
    for (k, l), (b, q) in coeff.items():
        dest = ((i+k) % N, (j+l) % N)
        e = j*k
        mult = a*b*2**((p+q)//2)
        for power, weight in ((0, 2), (e, -1), (-e, -1)):
            sign = -1 if power % N >= N//2 else 1
            eq[dest][(power % (N//2), (p+q) % 2)] += sign*weight*mult
full = [t for t in eq if all((t[0]*t[1]) % p for p in primes[1:])]
assert len(full) == 256
assert all(not any(eq[t].values()) for t in full)
partial = {k: v for k, v in eq[105, 105].items() if v}
assert set(partial) == {(0, 0)} and partial[0, 0] < 0
print("F210 nonzero coefficients:", len(coeff))
print("Full odd overlap equations reached and passed:", len(full))
print("Doubled equation at (105,105):", partial[0, 0])
