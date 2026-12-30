"""Exact reduction of the lifted cubic at 210. See Section 11.
A nonzero residue proves nonvanishing. Zero alone proves nothing.
"""
import runpy
from contextlib import redirect_stdout
from collections import defaultdict
from io import StringIO
from itertools import product
from math import isqrt
with redirect_stdout(StringIO()):
    data = runpy.run_path("parity.py")
N = data["N"]
p = 2521
assert all(p % d for d in range(2, isqrt(p)+1)) and (p-1) % 840 == 0
w = next(i for i in range(2,p) if pow(i,840,p)==1 and
         all(pow(i,840//q,p)!=1 for q in (2,3,5,7)))
sqrt2 = (pow(w,105,p)+pow(w,-105,p))%p
assert sqrt2**2%p==2
z = [pow(w,4*i,p) for i in range(N)]
def add(t,u):return ((t[0]+u[0])%N,(t[1]+u[1])%N)
def allowed(t):return t[0]*t[1]%N==0
def lift(a):
    d = defaultdict(int)
    h = defaultdict(int)
    for i,j in product(a, repeat=2):
        k = add(i,j)
        d[k]+=a[i]*a[j]
        h[k]+=a[i]*a[j]*z[i[1]*j[0]%N]
    D={}; bar={}
    for k in d:
        b=z[k[0]*k[1]%N]
        if b==1:
            assert (d[k]-h[k])%p==0
            D[k]=-d[k]*pow(2,-1,p)%p
        else:
            D[k]=(b*d[k]-h[k])*pow(1-b,-1,p)%p
        bar[k]=(-d[k]-D[k])%p
        assert (D[k]+b*bar[k]+h[k])%p==0
    out=defaultdict(int)
    for i,j in product(a,D):
        k=add(i,j)
        if allowed(k):
            out[k]+=a[i]*((z[(i[1]+j[1])*j[0]%N]-1)*bar[j]+
                          (1-z[j[1]*i[0]%N])*D[j])
    return {k:v%p for k,v in out.items() if v%p}
a={t:sign*sqrt2**e%p for t,(sign,e) in data['coeff'].items()}
assert all(allowed(i) and a[i]==a[data["rotate"](*i)] for i in a)
assert not lift({(0,0):1})
print('p, primitive 840th root, sqrt(2), zeta:',p,w,sqrt2,z[1])
def report(a):
    hits=lift(a)
    print(len(a),'inputs, nonzero residues',len(hits))
    if hits:
        k=min(hits)
        print('first output', k, hits[k])
report(a)
orbit=set()
t=(30,21)
for i in range(4):
    orbit.add(t)
    t=data["rotate"](*t)
assert len(orbit)==4 and not (orbit & set(a))
assert all(allowed(k) and k[0]%3==k[1]%3==0 for k in orbit)
b=a | {k:1 for k in orbit}
s=(35,54)
assert {sum(i in orbit for i in triple) for triple in product(b,repeat=3)
        if add(triple[0],add(triple[1],triple[2]))==s}=={1}
assert allowed(s) and lift(b)[s]==2271
report(b)
print("Output (35,54) is homogeneous of degree 1 in the extra orbit.")
