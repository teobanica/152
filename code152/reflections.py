"""Check the CUDA reflection counts by independent integer products. Python 3."""
from pathlib import Path
from math import prod
from itertools import combinations

expected = ['N modes ordered_pairs k1 k2 k3 k4 k5 errors']
for n in (30, 105, 210, 1155, 2310):
    primes = [p for p in (2,3,5,7,11) if n % p == 0]
    assert n == prod(primes)
    m = prod(2*p-1 for p in primes)-1
    bins = []
    for k in range(1,6):
        bins.append(sum(prod(2*(p-1)*(1 if p==2 else 2) for p in S)
                        for S in combinations(primes, k)))
    expected.append(' '.join(map(str, [n, m, m*m, *bins, 0])))
print(*expected, sep='\n')
assert expected == Path('reflections.txt').read_text().splitlines()[1:]
