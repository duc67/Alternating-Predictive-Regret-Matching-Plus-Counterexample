#!/usr/bin/env python3
"""Construct and check the 36 x 36 core for the Alt-PRM+ counterexample. Python 3.9+, standard library.

python3 construct.py --return-only  # search for the extra actions and stop
python3 construct.py          # use the three stored integer sequences
python3 construct.py --search # also recover those sequences from scratch
python3 construct.py --search --scan # also try each sixth reference height
python3 construct.py --write  # also export the rational matrix to core36.hex

No input files. All signs, LP pivots and replay comparisons are exact.
Floating point is used only for displaying approximations.
"""
from fractions import Fraction as Q
from math import gcd, lcm, isqrt
from functools import lru_cache
from itertools import count
from pathlib import Path
from argparse import ArgumentParser

HEIGHTS = (
    (5886,11932,12361,8593,4297,0,3111,6052,7290,7014,6340,5899,5780,5821),
    (4529,6191,9148,10017,8062,4031,0,2611,4614,5285,5119,4760,4544,4498),
    (3457,0,4144,8236,9143,6284,3142,0,1512,3046,3770,3824,3640,3502),
)

def dot(x,y):
    assert len(x)==len(y)
    return sum((a*b for a,b in zip(x,y) if a and b),Q(0))

def reversal():
    """The displacement recurrences. Index zero in code is position 27."""
    q=Q(56,13)
    f=[None]*27
    g=[None]*27
    f[13]=q+2
    for t in range(14,27):
        f[t]=f[t-1]-(0 if t==14 else q)
    f[0]=f[26]/2
    f[12]=2*f[13]-1
    for t in range(12,1,-1):
        f[t-1]=f[t]+q
    assert f[0]-f[26]==27-q

    g[13]=-q-2
    g[12]=2*g[13]
    for t in range(12,0,-1):
        g[t-1]=2*g[t]-(2*f[t]-f[t-1]+1)
    g[26]=2*g[0]
    for t in range(12,0,-1):
        k=14+t
        g[k-1]=g[k]+(f[k]-f[k-1])-(f[t]-f[t-1]+g[t]-g[t-1]+1)
    for t in range(1,14):
        assert g[t]>g[t-1] and g[t]+f[t]-g[t-1]-f[t-1]>=1
    assert all(g[t]-g[t-1]<g[t+14]-g[t+13] for t in range(1,13))
    return list(zip(f,g))

def signs(R,correction=None):
    """If correction is present, add the linear part from the sixth coordinate."""
    if min(map(min,R))<0: return False
    if correction is None: correction=[0]*len(R)
    for t in range(len(R)):
        inc=[a-b for a,b in zip(R[t],R[t-1])]
        def product(s):
            P=[max(0,2*a-b) for a,b in zip(R[s],R[s-1])]
            return dot(P,inc)+correction[t]-correction[t-1]
        if product(t-1)<=0 or (t in (0,13) and product(t)>=0):return False
    return True

def cycle(heights,exponent=66):
    # Test the provisional return before using it in the finite cycle.
    for t in range(1,14):
        assert sum((max(2*r[t]-r[t-1],0)-r[0])*(r[(t+1)%14]-r[t])
                   for r in heights)>0
    Y=reversal()
    h=[]
    for j in (0,1):
        low=min(2*y[j]-Y[t-1][j] for t,y in enumerate(Y))
        h.append(1<<int(max(0,-low)).bit_length())
    assert h==[64,2**20]
    for d in count():
        a=2**d
        B=h+[a*r[0] for r in heights]
        levels=[]; correction=[]
        for t,pair in enumerate(Y):
            z=list(pair)+[a*(Q(r[t-13]-r[0]) if t>=14 else
                               Q(r[-1]-r[0],2**(t+1))) for r in heights]
            levels.append([x+y for x,y in zip(B,z)])
            correction.append(t-dot(B,z))
        if signs(levels,correction):break
    assert d==14
    M=2**exponent
    R=[r+[M+Q(v,M)] for r,v in zip(levels,correction)]
    if not signs(R): return None
    H=B+[M]
    assert all(dot(H,[a-b for a,b in zip(r,H)])==t for t,r in enumerate(R))
    if exponent==66:
        def total(s):
            return sum(max(2*a-b,0)*(c-d) for a,b,c,d in zip(R[s],R[s-1],R[13],R[12]))
        assert 14<total(12)<15 and -5<total(13)<-4
        print('Period 27. All old-strategy signs and both target signs hold.')
    return R

def opening(V,W):
    """First observation from the individual vectors after observations 2 and 3."""
    assert W[1]>V[1]
    S=[max(Q(0),Q(v*W[1]-w*V[1],2*(W[1]-V[1]))) for v,w in zip(V,W)]
    assert all(0<=s<=2*v for s,v in zip(S,V))
    assert sum(s*(v-s) for s,v in zip(S,V))>0
    assert sum(max(0,2*v-s)*(w-v) for s,v,w in zip(S,V,W))>0
    return S


def minimize_sum(rows,n):
    """Exact dual simplex for min sum(u) with u >= 1 and every row.u >= 1.
    Use the shifted variables u-1, and add a violated constraint when
    the current relaxation is solved. Last entry of each dictionary row
    is its common positive denominator, penultimate entry is its constant.
    """
    def integers(values):
        den = lcm(*(x.denominator for x in values))
        return [int(x*den) for x in values]+[den]
    def update(row,pivot,j):
        f,row[j] = row[j],0
        if not f: return row
        v=[x*pivot[-1]+y*f for x,y in zip(row,pivot)]
        v[-1]=row[-1]*pivot[-1]
        g=gcd(*v)
        return [x//g for x in v]

    a=[integers(r) for r in rows]
    basic,free,table=[],list(range(n)),[]
    obj=[1]*n+[n,1]
    todo=set(range(len(a)))
    while True:
        i=min(range(len(table)), key=lambda i: Q(table[i][-2],table[i][-1]),default=None)
        if i is None or table[i][-2]>=0:
            u=[Q(1)]*n
            for h,r in zip(basic,table):
                if h<n: u[h]+=Q(r[-2],r[-1])
            v=integers(u) 
            err,k=min(((Q(sum(x*y for x,y in zip(a[k][:-1],v)),a[k][-1])-v[-1],k)
                       for k in todo),default=(0,None))
            if err>=0:
                assert min(u)>=1 and all(dot(r,u)>=1 for r in rows)
                assert sum(u)==Q(obj[-2],obj[-1]) and min(obj[:-2])>0
                # Positive reduced costs force all nonbasic variables to zero.
                return u
            todo.remove(k)
            row=[rows[k][h] if h<n else 0 for h in free]+[err/v[-1]]
            for h,r in zip(basic,table):
                if h<n and rows[k][h]:
                    row[:-1]=[x+rows[k][h]*Q(y,r[-1]) for x,y in zip(row[:-1],r)]
            i=len(table)
            table.append(integers(row))
            basic.append(n+k)
        r=table[i]
        choices=[(Q(obj[j],c),free[j],j) for j,c in enumerate(r[:-2]) if c>0]
        if not choices: return None
        j=min(choices)[2]
        pivot=[-z for z in r]
        pivot[j],pivot[-1]=r[-1],r[j]
        table[i]=pivot
        obj=update(obj,pivot,j)
        for k,row in enumerate(table):
            if k!=i and row[j]: table[k]=update(row,pivot,j)
        free[j],basic[i]=basic[i],free[j]


def construct(R, first, second, record):
    """Chronological move 2t-1 gives y^(t) and move 2t gives x^(t+1).
    Group 29 on each side is followed by group 3. The first two
    observations are the prefix. At move 5 begin the repeated block.
    """
    T=len(R); h=T//2
    K=len(R[0])
    assert T==2*h+1 and all(len(r)==K for r in R)
    I=range(1,2*T+5)
    Y,X=I[::2],I[1::2]
    def after(i): return 5 if i==I[-1] else i+1
    def index(i): return i-1 if i<=4 else 4+(i-5)%T

    # The first vectors use the opening formula. From move 3 the two
    # players follow the same phase path, offset by h+1.
    S={i:R[(h+1)*(i-3)%T] for i in I}
    S[-1]=S[0]=[0]*K
    S[1]=first
    S[2]=second
    if min(map(min,S.values()))<0: return None
    d={i:[Q(a-b) for a,b in zip(S[i],S[i-2])] for i in I}
    P={i:[Q(max(0,2*a-b)) for a,b in zip(S[i],S[i-2])] for i in I}
    credit={i:dot(P[i],d[after(after(i))]) for i in I}
    assert min(credit.values())>0
    def baselines(change):
        b={5:-sum((-1)**j*change[5+j] for j in range(T))/2}
        for i in range(5,I[-1]): b[i+1]=-b[i]-change[i]
        for i in (4,3,2,1): b[i]=-b[i+1]-change[i]
        return b

    # With zero group entry gains the following strict tests are linear in
    # reciprocal normalizers. Coefficients are computed on the unit vectors.
    # All opposite pairs. On two successive moves this checks retirement.
    # Summing the cyclic inequalities forces negative total improvement.
    pairs=[(i,j) for i in X for j in Y]
    D={(i,j):dot(P[i],d[after(j)]) for a,b in pairs for i,j in ((a,b),(b,a))}
    own={i:dot(P[i],d[i]) for i in I}
    init={j:dot(P[j],d[1]) for j in Y[1:]}
    def tests(u):
        w={i:u[index(i)] for i in I}
        change={i:w[i]*own[i] for i in I}
        b=baselines(change)
        # Sufficient strict condition for the unused final row at initialization.
        for j in Y[1:]: yield (T+3)*(b[1]+b[after(j)]+w[j]*init[j])-2*sum(w[i]*credit[i] for i in X if after(i)==j)
        for i,j in pairs:
            yield b[after(i)]+b[after(j)]+w[i]*D[i,j]+w[j]*D[j,i]
    n=T+4
    rows=list(zip(*(tests([Q(i==j) for j in range(n)]) for i in range(n))))
    u=minimize_sum(rows,n)
    if u is None: return None
    for power in (0,1,2,4,8,16,32,64,128,256):
        v=[Q(round(x*2**power),2**power) for x in u]
        if min(v)>0 and min(tests(v))>0: break
    else: raise ArithmeticError("No feasible dyadic rounding")
    assert power==128 and all((x*2**power).denominator!=2 for x in u)
    factor=2*max(v[index(i)]*sum(P[i]) for i in I)
    w={i:v[index(i)]/factor for i in I}

    p={i:[v*w[i] for v in P[i]] for i in I}
    m={i:1-sum(p[i]) for i in I}
    print(n, "variables,",len(rows)+n,"linear inequalities,",power,"rounding bits")

    def make(N):
        e={i:m[i]/(2*N*w[i]) for i in I}
        change={i:dot(p[i],d[i])+m[i]*e[i] for i in I}
        if sum(change[i] for i in range(5,T+5))>=0: return None
        b=baselines(change)
        assert all(b[i]+b[after(i)]==-change[i] for i in I)
        # Individual-versus-individual entries are zero. L fixes the
        # opposite individual actions' utilities against each issued group.
        L={i:[(b[after(i)]+v)/m[i] for v in d[after(i)]] for i in I}
        def upper(i,j):
            g=e[i] if i==after(j) else -e[i] if j==after(i) else 0
            return (b[after(j)]+g+dot(L[i],p[j]))/m[j]
        A=[[Q(0)]*K+[L[j][k] for j in Y] for k in range(K)]
        for i in X:
            row=[-x for x in L[i]]
            for j in Y:
                low,high=-upper(j,i),upper(i,j)
                if low>high: return None
                row.append(low if after(i)==j else high)
            A.append(row)
        # Last action is unused after the uniform opening.
        # Copy counts divided by N. Choose the last row to enforce
        # every column mean under the expanded uniform distribution.
        c=[Q(1,N)]*K+[Q(1)]*(T+3)
        g=d[1]+[e[1]]+[0]*(T+1)
        g.append(-dot(g,c[:-1]))
        for row in A: row.append(max(-b[after(i)] for i in X))
        A.append([-(b[1]+v)*sum(c)-dot(col,c[:-1])
                  for col,v in zip(zip(*A),g)])
        for j in Y:
            if dot(A[-1][:K],p[j])+A[-1][K+Y.index(j)]*m[j]>b[after(j)]: return None
        scale=1<<int(max(map(abs,(x for row in A for x in row)))).bit_length()
        if record is not None:
            record.update(regrets=S,probabilities=p,mass=m,reciprocals=w,
                          scale=scale,normalizers={i:1/(w[i]*scale) for i in I})
        print("Scale divisor = 2**"+str(scale.bit_length()-1))
        return [[a/scale for a in row] for row in A]

    lower=max(m[i]**2/(2*w[i]**2*credit[i]) for i in I)
    print("First candidate copy exponent",int(lower).bit_length())
    assert int(lower).bit_length()==369
    for power in count(int(lower).bit_length()):
        A=make(2**power)
        if A is not None:
            print("Copies per group = 2**"+str(power))
            return A,2**power



COPIES=(1,)*6+(2**410,)*30

def verify(A, trace=False, observe=None):
    """Replay from zero with no search data. Observer can only compare outputs."""
    B=tuple(tuple(-a for a in col) for col in zip(*A))
    uniform=tuple(Q(c,sum(COPIES)) for c in COPIES)
    x=y=uniform
    rx=ry=fx=fy=ux=uy=mx=my=(Q(0),)*36

    def update(matrix,R,p,opp):
        u=tuple(dot(row,opp) for row in matrix)
        b=dot(p,u)
        g=tuple(a-b for a in u)
        next_R=tuple(max(0,a+h) for a,h in zip(R,g))
        f=tuple(a+h for a,h in zip(next_R,g))  # signed prediction regret
        mass=tuple(c*max(0,h) for c,h in zip(COPIES,f))
        z=sum(mass)
        new=tuple(a/z for a in mass) if z else uniform
        return next_R,new,f,u,dot(g,new),z,g

    # At the end of iteration t, x holds the next strategy. The played
    # profile uses x BEFORE its update and y AFTER its update.
    seen={(x,y,rx,ry,fx,fy,mx,my,ux,uy):0}
    lookahead={0:(x,fx)}
    xs=[]; ys=[]; gaps=[]; dx=[]; dy=[]; weights=[]
    for t in range(1,32):
        xs.append(x)
        ry,y,fy,uy,change,zy,gy=update(B,ry,y,x)
        if observe: observe(2*t-1,ry,y,zy,gy)
        ys.append(y)
        dy.append(change)
        mx,my=ux,uy  # predictions used for the played profile
        old=rx
        played_fx=fx  # r_X^(t) produced x^(t) before this row observation
        rx,x,fx,ux,change,z,g=update(A,rx,x,y)
        if observe: observe(2*t,rx,x,z,g)
        dx.append(change)
        weights.append(z)
        gaps.append(max(ux)+max(uy))
        assert rx[5]>0 and ry[5]>0
        entering=6+(t-1 if t<=29 else t-28)
        assert old[entering]==0 and g[entering]>0 and x[entering]>=Q(1,2)
        assert sum(x[6:])==x[entering]
        if trace:
            print(t,float(change),float(z),float(gaps[-1]))
        # End of iteration t in Algorithm 2. Both regret vectors have
        # index t+1. The predictions used for play have indices t and t+1.
        state=xs[-1],y,rx,ry,played_fx,fy,mx,my,ux,uy
        if state in seen:
            assert (x,fx)==lookahead[seen[state]]  # also check the next row move
            break
        seen[state]=t
        lookahead[t]=x,fx
    assert t==31 and seen[state]==4 and len(seen)==31
    # A full period of played profiles consists of observations 4,...,30.
    def mean(seq):
        return tuple(sum(col)/27 for col in zip(*seq[3:30]))
    xb,yb=mean(xs),mean(ys)
    gap=max(dot(r,yb) for r in A)+max(dot(c,xb) for c in B)
    assert 27*gap==-sum(dx[3:30])==-sum(dy[4:31])
    assert Q(183,10**44)<gap<Q(184,10**44)
    assert Q(150,10**21)<min(gaps)<Q(151,10**21)
    for t in range(4,31):
        if t in (15,28):
            assert -Q(3,10**41)<dx[t-1]<-Q(2,10**41)
            assert 0<weights[t-1]<1
        else:
            assert 0<dx[t-1]<Q(6,10**47)
            assert weights[t-1]>10**6
    assert sum(a*b for a,b in zip(dx[3:30],weights[3:30]))>0
    print("Full state repeats at 4 and 31. Least period 27.")
    print("Minimum played gap at t =",1+gaps.index(min(gaps)))
    print("Two gaps, rounded for display only",float(gap),float(min(gaps)))
    print("All exact comparisons passed.")



# Optional reconstruction of the three paths in the table.
def solve(A,B,negative=False):
    # Solve A X = B. Check negative definiteness by the pivots if requested.
    n=len(A)
    C=[list(x)+list(y) for x,y in zip(A,B)]
    for j in range(n):
        if not C[j][j]:
            if negative: raise ValueError("not negative definite")
            k=next(i for i in range(j+1,n) if C[i][j])
            C[j],C[k]=C[k],C[j]
        p=C[j][j]
        if negative and p>=0: raise ValueError("not negative definite")
        C[j]=[Q(v,p) for v in C[j]]
        for i in range(n):
            if i!=j and C[i][j]:
                C[i]=[x-C[i][j]*y for x,y in zip(C[i],C[j])]
    return [r[n:] for r in C]

def basis(length,zeros,halves):
    fixed=set(zeros)|set(halves)
    n=(length+1)-len(fixed)
    R=[[0]*n for _ in range(length+1)]
    for i,t in enumerate(t for t in range(length+1) if t not in fixed):
        R[t][i]=1
    for t in halves:R[t]=[Q(z,2) for z in R[t-1]]
    R.append(R[0])
    H=[]
    for t in range(1,length+1):
        a=[(2*y-x if any(R[t]) else 0)-b for x,y,b in zip(R[t-1],R[t],R[0])]
        d=[y-x for x,y in zip(R[t],R[t+1])]
        H.append([[2**t*(x*v+y*u) for x,y in zip(a,d)] for u,v in zip(a,d)])
    return R,H

def stationary(R,H,w,derivative=True):
    # Fix u[0]=1 and maximize sum_t w[t] u^T H[t] u / 2 over the free heights.
    # M is the free Hessian, and the pivots certify strict concavity.
    A=[[dot(w,x) for x in zip(*row)] for row in zip(*H)]
    M=[a[1:] for a in A[1:]]
    u=[1]+[z for z, in solve(M,[[-a[0]] for a in A[1:]],True)]
    h=[dot(r,u) for r in R]
    valid=min(h)>=0 and all(not any(r) or 2*y>=x
                            for r,x,y in zip(R[1:-1],h,h[1:]))
    G=[[dot(row,u) for row in a] for a in H]
    F=[Q(dot(g,u),2) for g in G]
    # The rows of D are the gradients of F in the free coordinates.
    # Differentiate stationarity: dF/dw = -D M^{-1} D^T.
    J=None
    if derivative:
        D=[g[1:] for g in G]
        X=solve(M,list(zip(*D)))
        J=[[-dot(d,x) for x in zip(*X)] for d in D]
    return h,F,J,valid

@lru_cache(None)
def segment(left,right,m):
    """Optimize a gap of m free heights between consecutive zero positions.
    The two global endpoints equal one. Omit t=0 when starting there.
    Input weights are 1,2,...,2**m relative to the left endpoint.
    """
    # v_0=1 is fixed and v_i=2 h_i-h_{i-1}>=0 are free predictions.
    # Write the segment objective as v' A v.
    r=[[Q(left)]+[0]*m]
    A=[[Q(0)]*(m+1) for _ in range(m+1)]
    for t in range(m+1):
        if t<m:
            y=[Q(a,2) for a in r[-1]]
            y[t+1]+=Q(1,2)
        else:y=[right]+[0]*m
        d=[2**t*(b-a) for a,b in zip(r[-1],y)]
        r.append(y)
        if t>0 or not left:
            A[0]=[a-b for a,b in zip(A[0],d)]
            if t:A[t]=d
    H=[[a+b for a,b in zip(row,col)] for row,col in zip(A,zip(*A))]
    # Strict concavity follows from the square identity with endpoint
    # displacements zero. Solve on a face, adding or dropping constraints
    # until nonnegative variables and the exact first-order conditions hold.
    free=set(range(1,m+1))
    seen=set()
    while tuple(sorted(free)) not in seen:
        I=tuple(sorted(free))
        seen.add(I)
        sol=solve([[H[i][j] for j in I] for i in I],[[-H[i][0]] for i in I],True)
        v=[1]+[0]*m
        for i,(x,) in zip(I,sol):v[i]=x
        if min(v)<0:
            free.remove(v.index(min(v)))
            continue
        g=[dot(H[i],v) for i in range(1,m+1)]
        if any(u>0 for u in g):
            free.add(1+g.index(max(g)))
            continue
        assert all(z>=0 and u<=0 and z*u==0 for z,u in zip(v[1:],g))
        return dot(H[0],v)/2,tuple(i for i,t in enumerate(v) if t==0)
    raise ValueError("Active set repeated")

def patterns(n):
    """All zero sets. The score and binding constraints add across gaps."""
    for mask in range(1<<n):
        zeros=tuple(t+1 for t in range(n) if mask>>t&1)
        score=0
        halves=[]
        for a,b in zip((0,)+zeros,zeros+(n+1,)):
            v,at_zero=segment(int(a==0),int(b==n+1),b-a-1)
            score+=2**a*v
            halves.extend(a+t for t in at_zero)
        if score>0:
            R,H=basis(n,zeros,halves)
            _,F,_,valid=stationary(R,H,[Q(1)]*n,False)
            assert valid and sum(F)==score
            yield zeros,tuple(halves),R,H,score

def quantize(rows,coeff):
    # Round sqrt(coeff[j])*h[j,t] exactly, to nearest with half-integers up.
    for bits in count():
        scale=1<<bits
        pts=tuple(tuple((isqrt(int(4*c*(scale*x)**2))+1)//2 for x in r[:-1])
                  for r,c in zip(rows,coeff))
        l=len(pts[0])
        if all(sum((max(2*r[t]-r[t-1],0)-r[0])*(r[(t+1)%l]-r[t])
               for r in pts)>0 for t in range(1,l)):
            return scale,pts

def jointly(n,choice,verbose=False,history=None):
    k=len(choice)
    w=[Q(1)]*n
    coeff=[Q(1,k)]*k
    def evaluate(w):
        return [stationary(R,H,w) for _,_,R,H,_ in choice]
    values=evaluate(w)
    # Newton step for equal total product across times and equal weighted
    # sum across scalar contacts. Maintain sum(w)=n and sum(coeff)=1.
    for i in range(n):
        rows,G,derivatives,valid=zip(*values)
        F=[dot(coeff,x) for x in zip(*G)]
        S=[dot(w,g) for g in G]
        if history is not None: history.append(min(F))
        if max(S)<=0:
            if verbose:print('  contacts',k,'upper bounds nonpositive after',i,'steps')
            return
        if min(F)>0 and all(valid):
            if verbose:
                print('  contacts',k,'positive after',i,'steps')
                print('  squared baselines',*coeff)
            return quantize(rows,coeff)
        # Each row of G gives the products of one unit-baseline path.
        # Its weighted maximum S has derivative that same row of G.
        # The last two rows preserve the two normalizations.
        J=[[dot(coeff,x) for x in zip(*row)] for row in zip(*derivatives)]
        K=[r+list(g)+[1,0] for r,g in zip(J,zip(*G))]
        K+=[g+[0]*k+[0,1] for g in G]
        K+=[[1]*n+[0]*(k+2),[0]*n+[1]*k+[0,0]]
        rhs=[-x for x in F+S]+[0,0]
        step=solve(K,[[z] for z in rhs])
        # Use fixed precision to keep the rational solves small. Try a
        # half step initially and halve again if weights or curvature fail.
        grid=1<<16
        denom=2 if i==0 else 1
        while denom<=grid:
            nxt=[Q(round(grid*(x+d/denom)),grid)
                 for x,(d,) in zip(w+coeff,step)]
            nxt[n-1]=n-sum(nxt[:n-1])
            nxt[-1]=1-sum(nxt[n:-1])
            if min(nxt)>0:
                try:
                    values=evaluate(nxt[:n])
                    w,coeff=nxt[:n],nxt[n:]
                    break
                except ValueError:
                    pass
            denom*=2
        else:return



def find(verbose=False,explain=False):
    """Try each length, then the subsets of zero positions in binary order.
    In a collection, bit j selects retained subset j in that same order.
    Heights, their zero positions, and the number of paths are outputs.
    """
    for n in count(1):
        choices=list(patterns(n))
        if verbose:print('length',n,'admissible patterns',len(choices))
        if explain and choices:
            print('  zero sets with positive optimum:',[a[0] for a in choices])
        for mask in range(1,1<<len(choices)):
            trial=[x for j,x in enumerate(choices) if mask>>j&1]
            # At a common zero, the product is nonpositive.
            if set.intersection(*(set(x[0])for x in trial)):continue
            history=[] if explain else None
            ans=jointly(n,trial,history=history)
            if explain:
                print('  trying', [a[0] for a in trial], 'accepted' if ans else 'rejected')
            if ans:
                if verbose:print('zeros and binding predictions',[(z,h)for z,h,*_ in trial])
                if explain:
                    print('Smallest sum weighted by 2**t before rounding:')
                    for i,x in enumerate(history):
                        print('  Newton step',i,'minimum (rounded for display)',format(float(x),'.8g'))
                return n,*ans



def explain_return():
    """Run only the search. This function and its callees never read HEIGHTS."""
    k,multiplier,rows=find(True,True)
    print('Number of additional actions',len(rows))
    print('Individual actions = 2 +',len(rows),'+ 1 =',3+len(rows))
    print('Period = 2 *',k,'+ 1 =',2*k+1)
    print('First successful rounding multiplier',multiplier)
    print('Action, reference height, then the',k,'interior heights')
    for i,r in enumerate(rows,3): print(i,*r)

    # Position p in a row of the table is cycle position k+p.
    # A temporary path has its reference at both endpoints. Closing the
    # actual cycle halves the displacement once on the right and k+1
    # times on the left. This changes only the first and last products.
    trial=[[*r,r[0]] for r in rows]
    closed=[[r[0]+Q(r[-1]-r[0],2**(k+1)),*r[1:],Q(r[0]+r[-1],2)]
            for r in rows]
    def products(paths,p):
        return [(max(0,2*a[p]-a[p-1])-r[0])*(a[p+1]-a[p])
                for r,a in zip(rows,paths)]
    print('Position s | update s+1 | individual terms | sum | sum with actual endpoints')
    for p in range(1,k+1):
        a=products(trial,p)
        b=products(closed,p)
        print(k+p,'|',k+p+1,'|',*a,'|',sum(a),'|',sum(b))
        assert sum(a)>0 and sum(b)>0
    print('All return inequalities are strict. The full game is checked separately.')

def try_height(heights,exponent,record):
    R=cycle(heights,exponent)
    if R is None: return None
    return construct(R, opening(R[0],R[1]), opening(R[14],R[15]), record)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--search',action='store_true',help="also rerun the return search")
    parser.add_argument('--write',action='store_true',help="export the generated core to a new core36.hex")
    parser.add_argument('--scan',action='store_true',help='also rerun the slower search over sixth reference heights')
    parser.add_argument('--return-only',action='store_true',help='rediscover and display the return paths without constructing the game')
    args=parser.parse_args()
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    if args.return_only:
        if args.write or args.scan or args.search:
            parser.error('Use --return-only on its own.')
        return explain_return()
    heights=HEIGHTS
    if args.search:
        length,den,heights=find(verbose=True)
        assert (length,den,heights)==(13,8192,HEIGHTS)
        print("The search recovered all 42 integer heights.")
    record={}
    for exponent in count(0 if args.scan else 66):
        ans=try_height(heights,exponent,record)
        if ans is not None: break
        print('Rejected sixth reference 2**'+str(exponent))
    print('Sixth reference = 2**'+str(exponent))
    assert exponent==66
    A,N=ans
    assert N==2**410 and record['scale']==2**70
    assert len(A)==36 and all(len(r)==36 and max(map(abs,r))<=1 for r in A)
    if args.write:
        # Base 16 avoids Python's decimal integer length limit.
        data=''.join(','.join(f'{v.numerator:x}/{v.denominator:x}' for v in row)+'\n' for row in A)
        with Path('core36.hex').open('xb') as f:f.write(data.encode('ascii'))
    seen=[]
    def compare(i,r,p,z,g):
        if i>58:return
        assert [a*record["scale"] for a in r[:6]]==record["regrets"][i]
        assert list(p[:6])==record["probabilities"][i]
        assert sum(p[6:])==record["mass"][i] and z==record["normalizers"][i]
        assert p[6+(i-1)//2]==sum(p[6:])
        seen.append(i)
    verify(A,observe=compare)
    assert len(seen)==58
    print("Verified all 58 prescribed moves from the generated matrix.")

if __name__=="__main__":
    main()
