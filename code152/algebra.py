"""Small exact checks for the orbit count and residue projections. Python 3.10+."""
from math import gcd, isqrt

def count(n, pairs):
    def canonical(i,j):
        return min((i,j),(-j%n,i),(-i%n,-j%n),(j,-i%n))
    return len({canonical(i,j) for i,j in pairs})

for n in (2,3,4,6,9,16,27,30,105,210):
    d=count(n,((u,v) for u in range(n) for v in range(n) if u*v%n==0))
    c=3 if n%2 else 5 if n%4 else 8
    assert 4*d==sum(gcd(n,u) for u in range(n))+c
    print("Cyclic",n,"linear dimension",d)
vectors=[(u,v) for u in range(3) for v in range(3)]
pairs=[(x,y) for x in vectors for y in vectors if sum(a*b for a,b in zip(x,y))%3==0]
def neg(x):
    return tuple(-a%3 for a in x)
d=len({min((x,y),(neg(y),x),(neg(x),neg(y)),(y,neg(x))) for x,y in pairs})
assert d==9
print("Z3 x Z3 linear dimension",d)

def field(n):
    q=n+1
    while any(q%a==0 for a in range(2,isqrt(q)+1)):
        q+=n
    for t in range(2,q):
        w=pow(t,(q-1)//n,q)
        if len({pow(w,i,q) for i in range(n)})==n:
            return q,w
    raise AssertionError("root not found")

def rank(A,q):
    # Sparse row elimination on entries indexed by physical coordinates.
    rows={}
    for (i,j),v in A.items():
        rows.setdefault(i,{})[j]=v
    pivots={}
    for row in rows.values():
        while row:
            j=min(row)
            if j not in pivots:
                inv=pow(row[j],-1,q)
                pivots[j]={k:v*inv%q for k,v in row.items()}
                break
            c=row[j]
            for k,v in pivots[j].items():
                a=(row.get(k,0)-c*v)%q
                if a: row[k]=a
                else: row.pop(k,None)
    return len(pivots)

def add(items,q):
    total={}
    for A in items:
        for ij,v in A.items():
            total[ij]=(total.get(ij,0)+v)%q
    return {ij:v for ij,v in total.items() if v}

def check(p,k):
    n=p**k
    q,w=field(n)
    roots=[pow(w,t,q) for t in range(n)]
    def box(a,r,b,s):
        # P(a,r) U P(b,s) U^* without a square root of n.
        inv=pow(n,-1,q)
        f=[sum(roots[t*j%n] for j in range(b,n,p**s))*inv%q for t in range(n)]
        return {(i,l):f[i-l] for i in range(a,n,p**r) for l in range(n) if f[i-l]}
    def overlap(A,B):
        return sum(v*B.get((j,i),0) for (i,j),v in A.items())%q
    h=k//2
    projections=[box(0,h,0,h)]
    assert rank(projections[0],q)==p**(k-2*h)
    blocks=[]
    for j in range(1,h+1):
        m=p**(k-2*j)
        seen=set()
        for a in range(0,p**j,p**(j-1)):
            for b in range(0,p**j,p**(j-1)):
                if a==b==0: continue
                B=box(a,j,b,j)
                assert rank(B,q)==m
                projections.append(B)
                if (a,b) in seen: continue
                u,v=a,b
                for _ in range(4):
                    assert (u,v) not in seen
                    seen.add((u,v))
                    u,v=-v%(p**j),u
                C=[box(a+t*p**j,k-j,b,j) for t in range(m)]
                D=[box(a,j,b+t*p**j,k-j) for t in range(m)]
                for L in (C,D):
                    assert add(L,q)==B and all(rank(A,q)==1 for A in L)
                    assert all(overlap(A,A2)==int(i==l) for i,A in enumerate(L) for l,A2 in enumerate(L))
                assert all(m*overlap(A,A2)%q==1 for A in C for A2 in D)
                blocks.append(m)
    assert add(projections,q)=={(i,i):1 for i in range(n)}
    assert 1+sum(blocks)==(n+(3 if k%2==0 else 4-p))//4
    assert len(blocks)==h*(p*p-1)//4
    print("N",n,"modulus",q,"algebra",1+sum(t*t for t in blocks),
          "maximal abelian",1+sum(blocks),"center",1+len(blocks))
for example in ((3,1),(3,2),(3,3),(3,4),(5,3)):
    check(*example)

# Blocks after fixing the coordinate axes. Enumerate the free
# children (row residue nonzero, column residue zero on the parent).
for p,k in ((3,2),(3,3),(3,4),(5,3)):
    h=k//2
    axis=(p-1)//2
    sizes=[]
    for j in range(1,h+1):
        m=p**(k-2*j)
        sizes += [m]*(axis*axis)
        groups={}
        for y in range(1,m):
            t=1
            while y%(t*p)==0:
                t*=p
            a=(t,y%(t*p))
            groups[a]=groups.get(a,0)+1
        sizes += sorted(groups.values())*axis
    fixed=p**(k-2*h)+4*axis*h
    assert fixed+4*sum(sizes)==p**k
    assert len(sizes)==h*(2*k-2*h-1)*axis*axis
    assert sum(sizes)==(p**k+(4-p if k%2 else 3))//4-1-axis*h
    print("Dephased N",p**k,"fixed",fixed,"torus",sum(sizes),"local center",len(sizes))

# Coefficient identity for the quadratic obstruction. The two
# cross products reduce as a multiset to zero and the output product.
for n in (2,3,4,8,9,16,25,27,32,49,64,81,125):
    pairs=[(u,v) for u in range(n) for v in range(n) if (u*v)%n==0]
    for a,b in pairs:
        for c,d in pairs:
            s,t=(a*d)%n,(b*c)%n
            assert min(s,t)==0 and max(s,t)==(a+c)*(b+d)%n
    print("N",n,"allowed ordered pairs",len(pairs)**2)
assert (2*3)%6==0 and (3*2)%6==0
assert (2*2)%6!=0 and (3*3)%6!=0
