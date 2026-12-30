"""Dimension counts from independent rectangle choices."""
from itertools import product


def orientations(p,k):
    # Exhaustive orientations on residue rectangles, independent of tree formula.
    # Rotation interchanges horizontal and vertical. For each orbit requiring
    # both, use equality of all values on its first box.
    N=p**k
    cells=range(N*N)
    def turn(z): i,j=divmod(z,N);return (-j%N)*N+i
    def merge(P,s,t):
        while P[s]!=s: s=P[s]
        while P[t]!=t: t=P[t]
        if s!=t: P[t]=s
    def dim(P):
        return sum(i==x for i,x in enumerate(P))
    initial=list(cells)
    for z in cells: merge(initial,z,turn(z))
    blocks=set((t,a,b) for t in range(k) for a in range(p**t)
               for b in range(p**(k-1-t)))
    options=[]
    while blocks:
        t,a,b=B=min(blocks)
        orbit=[]
        while B not in orbit:
            orbit.append(B);blocks.remove(B)
            r,u,v=B
            B=(k-1-r,-v%p**(k-1-r),u)
        rows=range(a,N,p**t);cols=range(b,N,p**(k-1-t))
        A=[(i*N+b,i*N+j) for i in rows for j in cols if j!=b]
        B=[(a*N+j,i*N+j) for j in cols for i in rows if i!=a]
        if len(orbit)==1:
            for x,y in A+B: merge(initial,x,y)
        else: options.append([A,B])
    raw=deph=0
    for config in product(*options):
        P=initial.copy()
        for pairs in config:
            for x,y in pairs: merge(P,x,y)
        raw=max(raw,dim(P))
        for i in range(N): merge(P,0,i);merge(P,0,i*N)
        deph=max(deph,dim(P)-1)
    h=k//2
    if p==2:
        target=(1,0) if k==1 else (N//4+h+1,N//4)
    else:
        z=(N+3)//4 if k%2==0 else (N-p+4)//4
        target=z,z-1-h*((p-1)//2)
    assert (raw,deph)==target,(p,k,raw,deph,target)
    print('F',N,'local maximum [all, dephased]',raw,deph)



if __name__ == "__main__":
    for pair in ((2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(5,2),(7,1)):
        orientations(*pair)
