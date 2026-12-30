"""Independent coefficient checks for Section 10. Standard library only."""
from itertools import product


class Polynomial:
    """Laurent polynomials over F_2, represented by their nonzero monomials."""
    def __init__(self, *terms):
        self.terms = frozenset(terms)

    def __add__(self, other):
        return Polynomial(*(self.terms ^ other.terms))

    def __mul__(self, other):
        answer = set()
        for i in self.terms:
            for j in other.terms:
                answer.symmetric_difference_update({tuple(x+y for x, y in zip(i, j))})
        return Polynomial(*answer)

    def __pow__(self, exponent):
        assert exponent == 2
        return self * self

    def __eq__(self, other):
        return self.terms == other.terms


def check_four_points():
    a, b, c, d = (Polynomial(tuple(int(i == j) for j in range(4))) for i in range(4))
    p_num = [c**2, c*d, a*c, a*d]
    q_num = [b**2, a*b, b*d, a*d]
    zero = Polynomial()
    s = a+b+c+d
    p = sum(p_num, zero)
    q = sum(q_num, zero)
    denom = (a+c)**2*(a+b)**2
    assert denom + sum((i*j for i, j in zip(p_num, q_num)), zero) == a**2*s**2
    assert denom + p*q == (a+d)*s*(a+b)*(a+c)
    B, C, D = a*b+c*d, a*c+b*d, a*d+b*c
    for (i, j), expected in zip([(1, 3), (2, 3), (1, 2)], [B*D, C*D, B*C]):
        value = denom+p*q+p*(q_num[i]+q_num[j])+q*(p_num[i]+p_num[j])
        assert value == a**2*s**2+expected
    print('OK: four-point elimination and all three binary linear forms')


def weight(u):
    return Polynomial(u, tuple(-x for x in u))


def check_laurent():
    a, b, c, d = [weight((1, i, j)) for j in (1, -1) for i in (1, -1)]
    s, t, u = [weight(v) for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    assert a+b+c+d == s*t*u
    assert a*b+c*d == (s*u)**2
    assert a*c+b*d == (s*t)**2
    assert a*d+b*c == (t*u)**2
    print('OK: cyclotomic weight identities as formal Laurent polynomials')


def check_even():
    # Coefficients are vectors in the basis (1, cos(P+stQ), cos(P), cos(Q))
    # with four entries. The two summands are ordered by the p-coordinate.
    axes = [(0, 0), (1, 0), (0, 1)]
    swap = [0, 2, 1]
    checks = 0
    for mixed, target in product([False, True], axes+[(1, 1)]):
        actual = {}
        for i, (a, b) in enumerate(axes):
            for j, (c, d) in enumerate(axes):
                if ((a+c) % 2, (b+d) % 2) != target:
                    continue
                coeff = [2, 0, 0, 0]
                coeff[3 if mixed else 0] -= (-1)**(b*c)
                coeff[2 if mixed else 1] -= (-1)**(d*a)
                actual[i, swap[j]] = tuple(coeff)
        standard = (2, 0, -1, -1) if mixed else (1, -1, 0, 0)
        if target == (1, 1):
            expected = ({(1, 1): (2, 0, 1, -1), (2, 2): (2, 0, -1, 1)}
                        if mixed else {(1, 1): (1, 1, 0, 0), (2, 2): (3, -1, 0, 0)})
        else:
            positions = {(0, 0): [(0, 0), (1, 2), (2, 1)],
                         (1, 0): [(1, 0), (0, 2)], (0, 1): [(2, 0), (0, 1)]}
            expected = {ij: standard for ij in positions[target]}
        assert actual == expected
        checks += 1
    print('OK: all', checks, 'binary outputs and odd placements at order 2pq')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check_four_points()
    check_laurent()
    check_even()
