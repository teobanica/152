"""Check the decompositions in the quadratic Fourier equations."""
from itertools import product

def group(p, k):
    return list(product(range(p), repeat=k))


def add(x, y, p, a=1):
    return tuple((u+a*v) % p for u, v in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def f(x):
    return dot(x, x)


def nine_geometry():
    V = group(3,2)
    for t in (1,2):
        def J(u):
            return (-t*u[1]%3,t*u[0]%3)
        for u in V[1:]:
            v = J(u)
            pairs = []
            for a,b in product(V,V):
                c,e = add(u,a,3,-1),add(v,b,3,-1)
                if dot(a,b)%3 or dot(c,e)%3 or dot(b,c)%3==0:
                    continue
                assert b==J(a) and e==J(c)
                pairs.append(tuple(sorted((f(a)%3,f(c)%3))))
            opposite = 3-f(u)%3
            assert sorted(pairs)==sorted([(1,2)]*4+[(opposite,opposite)]*2)
        assert all(dot(u,u)%3 for u in V[1:])
    print('Standard order 9: both quadratic counts verified.')



def cyclic(p,q):
    # For output (x,y) with x=(u,sv), y=(u,tv), each component belongs
    # to one summand only in any admissible decomposition.
    points = list(product(range(p),range(q)))
    def diff(x,y):
        return ((x[0]-y[0])%p, (x[1]-y[1])%q)
    def allowed(x,y):
        return x[0]*y[0]%p == x[1]*y[1]%q == 0
    support=[(x,y) for x in points for y in points if allowed(x,y)]
    zero=(0,0)
    count=0
    for u,v,s,t in product(range(1,p),range(1,q),(-1,1),(-1,1)):
        x=(u,s*v%q)
        y=(u,t*v%q)
        terms=set()
        for a,b in support:
            c,d=diff(x,a),diff(y,b)
            if allowed(c,d):
                terms.add(((a,b),(c,d)))
        axes=((x,zero),(zero,y))
        mixed=(((u,0),(0,y[1])),((0,x[1]),(u,0)))
        assert terms == {axes,axes[::-1],mixed,mixed[::-1]}
        count+=1
    print("Order",p*q,"signed targets verified:",count)


if __name__ == "__main__":
    nine_geometry()
    for p,q in ((2,3),(2,5),(3,5),(5,7)):
        cyclic(p,q)
