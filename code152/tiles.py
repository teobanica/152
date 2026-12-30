"""Check maximal local torus counts by enumerating geometric tile partitions."""
from functools import lru_cache
from itertools import product


@lru_cache(None)
def tiles(p, d):
    # (r,a,b) denotes x=a mod p^r and y=b mod p^(d-r).
    if d == 0:
        return {((0, 0, 0),)}
    out = set()
    for kids in product(tiles(p, d-1), repeat=p):
        a = [(r+1, j+p*x, y) for j, kid in enumerate(kids) for r, x, y in kid]
        b = [(r, x, j+p*y) for j, kid in enumerate(kids) for r, x, y in kid]
        out.add(tuple(sorted(a)))
        out.add(tuple(sorted(b)))
    return out


def maximal(p, d, kind, freeze):
    n = p**d
    @lru_cache(None)
    def tile(r, a, b):
        return sum(1 << (n*x+y) for x in range(a, n, p**r)
                   for y in range(b, n, p**(d-r)))

    patterns = set()
    for tiling in tiles(p, d):
        blocks = set()
        for r, a, b in tiling:
            t = tile(r, a, b)
            if kind in ('I', 'J'):
                other = (r, (-a-1) % 2**r, (-b-(kind == 'J')) % 2**(d-r))
                if other not in tiling:
                    break
                t |= tile(*other)
            if not freeze or b:
                blocks.add(t)
        else:
            patterns.add(frozenset(blocks))

    # Inclusion asks if each old free block is a union of new free blocks.
    union = {s: sum(s) for s in patterns}
    answer = 0
    def contains(t, s):
        if union[s] & ~union[t]:
            return False
        if kind == 'T':
            return s <= t
        return all(not (a & b) or (a & b) == b for a in s for b in t)
    for s in patterns:
        if not any(len(t) > len(s) and contains(t, s) for t in patterns):
            answer += 1
    return answer


for p, last in ((2, 4), (3, 3), (5, 2)):
    T, A, I, H, J = [1], [1], [1], [1], [1]
    for d in range(last+1):
        if d:
            T.append(2 if d == 1 else 2*T[-1]**p - T[-2]**(p*p))
            A.append(A[-1]*T[d-1]**(p-1))
            if p == 2:
                I.append(1 if d == 1 else I[-1]*J[-1] + T[d-1] - T[d-2]**2)
                H.append(H[-1]*J[-1])
                J.append(1 if d == 1 else 2*T[d-1] - T[d-2]**2)
        assert len(tiles(p, d)) == T[d]
        # Equal-size tiles allow a direct inclusion test for the nonsymmetric case.
        if p != 2 or d <= 3:
            assert maximal(p, d, 'T', True) == A[d]
        if p == 2:
            assert maximal(p, d, 'I', False) == I[d]
            assert maximal(p, d, 'I', True) == H[d]
            assert maximal(p, d, 'J', False) == J[d]
            print(f'p={p}, d={d}: T={T[d]}, I={I[d]}, H={H[d]}, J={J[d]}')
        else:
            print(f'p={p}, d={d}: T={T[d]}, A={A[d]}')
