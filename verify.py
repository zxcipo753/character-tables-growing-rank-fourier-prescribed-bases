#!/usr/bin/env python3
"""Small, deterministic exact checks for the manuscript. No packages or network required."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, isqrt, prod


def lcm(*values):
    """Least common multiple of positive moduli, also on Python 3.8."""
    return reduce(lambda a, b: a // gcd(a, b) * b, values, 1)


if not __debug__:
    raise SystemExit("Checks require assertions. Rerun without -O.")

cache = lru_cache(maxsize=None)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(A):
    return list(map(list, zip(*A)))


def mm(A, B, p=0):
    cols = tr(B)
    C = [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in A]
    return [[x % p for x in r] for r in C] if p else C


def plus(A, B, scale=1, p=0):
    return [[(a + scale*b) % p if p else a + scale*b
             for a, b in zip(r, s)] for r, s in zip(A, B)]


def kron(A, B):
    return [[a*b for a in r for b in s] for r in A for s in B]


def elim(A, p, inv=False):
    # Gauss-Jordan elimination, with an optional augmented identity.
    n = len(A)
    if n == 0:
        return [] if inv else 0
    w = len(A[0])
    assert not inv or n == w
    R = [list(row) + ([int(i == j) for j in range(n)] if inv else [])
         for i, row in enumerate(A)]
    r = 0
    for j in range(w):
        k = next((i for i in range(r, n) if R[i][j] % p), None)
        if k is None:
            continue
        R[r], R[k] = R[k], R[r]
        a = pow(R[r][j], -1, p)
        R[r] = [x*a % p for x in R[r]]
        for i in range(n):
            if i != r and R[i][j] % p:
                R[i] = [(x-R[i][j]*y) % p for x, y in zip(R[i], R[r])]
        r += 1
    if inv:
        assert r == n
        return [row[w:] for row in R]
    return r


def perm_sign(x):
    return (-1)**sum(x[i] > x[j] for i in range(len(x)) for j in range(i+1, len(x)))


def numerical_margins():
    # Rational margins in (7), (8), the time transfer and the degree tails.
    assert (Fraction(39,20)-Fraction(1,16))**2/2 > Fraction(178,100)
    assert (Fraction(8,5)*Fraction(31,32))**4 > 2
    assert 8+Fraction(1,4)-25 < -16
    assert 16*2**105 < 2**112
    assert 16*32 < 4096
    # Pair d=2r and 2r+1 and round the odd term upwards.
    R = 200
    tail = Fraction(4*(4*(R+1)+1),2**(R-1))
    assert tail < Fraction(1,2**180)
    assert 1/(1-tail)-1 < Fraction(1,2**130)
    assert 3*Fraction(1,2**130) < Fraction(1,2**120)
    print("OK  exact rational margins and paired geometric tail at degree 400")


def rigidity_test():
    # One common slot wire, with right slices as in (9). Compare all coefficients.
    dims = (1, 1, 2)
    labels = [(a, i, j) for a, d in enumerate(dims)
              for i, j in product(range(d), repeat=2)]
    n = len(labels)
    for r in range(1, n+1):
        rows = [[(j, (i+2)*(j+1)) for j in range(n)
                 if (j-3*i) % n < (r+i) % (r+1)] for i in range(n)]
        assert max(map(len, rows)) == r
        S = [[dict(row).get(j, 0) for j in range(n)] for row in rows]
        wire = Counter()
        for h, (a, i, j) in enumerate(labels):
            for k, t in product(range(dims[a]), range(r)):
                if t < len(rows[h]):
                    u, weight = rows[h][t]
                    wire[u, u, (a, i, k), (a, j, k)] += weight
        for u, v in product(range(n), repeat=2):
            for a, i, k in labels:
                for b, j, h in labels:
                    want = S[labels.index((a, i, j))][u] if u == v and a == b and k == h else 0
                    assert wire[u, v, (a, i, k), (b, j, h)] == want

    # Direct and skipping wires. The deleted states are independent formal inputs
    # in the cut circuit. Check the exact resulting factorization as well as rank.
    p, n = 101, 13
    cases = 0
    for seed in range(12):
        edges, depth = [], [0]*n
        for h in range(3*n):
            v = n+h
            size = 1+(7*h+seed) % (n+1)
            src = sorted(range(v), key=lambda i: ((i+7)*(i+seed+5*h+1)) % 71)[:size]
            edges.append([(i, 1+(i+3*h+seed) % 97) for i in src])
            depth.append(1+max(depth[i] for i in src))
        def run(cut):
            basis = eye(n+len(cut))
            states = basis[:n]
            for h, edge in enumerate(edges):
                if h in cut:
                    out = basis[n+cut[h]]
                else:
                    out = [sum(w*states[i][j] for i,w in edge) % p
                           for j in range(len(basis))]
                states.append(out)
            return states
        old = run({})
        for lim in (1, 2, 4, 8, 12, 15):
            cut = {h:i for i,h in enumerate(h for h,e in enumerate(edges) if len(e) > lim)}
            new = run(cut)
            assert (lim+1)*len(cut) <= sum(map(len, edges))
            B = [row[:n] for row in new[-n:]]
            assert all(sum(x != 0 for x in row) <= lim**d for row,d in zip(B,depth[-n:]))
            change = plus(old[-n:], B, -1, p)
            assert elim(change,p) <= len(cut)
            if cut:
                coeff = [row[n:] for row in new[-n:]]
                assert mm(coeff, [old[n+h] for h in cut], p) == change
            cases += 1

    # Both adjustable-height inequalities and the optimized trapezoid.
    lam = Fraction(1,16)
    assert (Fraction(1,4)-lam**2)/(1+lam) >= Fraction(1,8)
    for a in [Fraction(1,2**i) for i in range(14)]:
        c0 = a*lam/64
        assert 8*lam*2*c0 <= a*lam**2/4
    for h in range(21):
        xi = Fraction(h,40)
        # If y=1-2x, then y^2=2 xi^2/(1+xi^2). Use only rational squares.
        y2 = 2*xi**2/(1+xi**2)
        assert 0 <= y2 < 1 and y2 == xi**2*(2-y2)
        assert (2-y2)*(1+xi**2)**2 == 2*(1+xi**2)
    assert 2*(1+xi**2) == Fraction(10,4)
    for L in [Fraction(1),Fraction(3,2),Fraction(2),Fraction(5,2)]:
        R = 1/L
        T = (L+R)/2
        assert 1+(L-R)**2/4 == T**2
        for u,v in product(range(-3,4),repeat=2):
            z = [-u+L*v,-u-L*v,u+R*v,u-R*v]
            assert max(z[i]+z[j] for i,j in [(0,2),(0,3),(1,2),(1,3),(2,3)]) == 2*max(u,T*abs(v))
    print(f"OK  sparse lifts, {cases} circuit cuts, rigidity margins and trapezoid identities")


def time_test():
    # Feedback loop with three states and two inputs, all three states read.
    p = 101
    C = [[0, 0, 3], [2, 0, 0], [0, 5, 0]]
    A = [[1, 0], [0, 4], [0, 0]]
    base = mm(elim(plus(eye(3), C, -1), p, True), A, p)
    assert any(x for row in base for x in row)
    for t in range(1, 9):
        J = [[int(i == j+1) for j in range(t)] for i in range(t)]
        R = plus(eye(t), J)
        B = [[comb(j, i) for j in range(t)] for i in range(t)]
        D = mm(mm(B, J), elim(B, p, True), p)
        assert elim(plus(R, D, -1), p) == 1
        def transfer(S):
            Z = plus(eye(3*t), kron(C, S), -1, p)
            return mm(elim(Z, p, True), kron(A, S), p)
        full, trunc = transfer(R), transfer(D)
        assert elim(plus(full, trunc, -1), p) <= 3
        assert max(sum(x != 0 for x in r) for r in trunc) <= t*2**(t-1)
        for i, j, h in product(range(3), range(2), range(t)):
            assert full[i*t+h][j*t+h] == base[i][j]
            assert not any(full[i*t+h][j*t+h+1:(j+1)*t])
    print("OK  time expansion on a feedback system, 8 horizons")


def basis_derivative_test():
    p = 1009
    C = [[0,0,3],[2,0,0],[0,5,0]]
    A = [[1,0],[0,4],[7,0]]
    L = [[0,2,0],[0,0,5]]
    W = plus(eye(3), C, -1, p)
    Winv = elim(W,p,True)
    V = mm(Winv,A,p)
    propagator = mm(L,Winv,p)
    for j in range(10):
        dC,dA,dL = ([[int(v != 0)*(j+3*i+4*k+1)**2 for k,v in enumerate(row)]
                       for i,row in enumerate(M)] for M in (C,A,L))
        # Solve over dual numbers by a lower block triangular ordinary solve.
        lift = [row+[0]*3 for row in W]+[[-v for v in z]+row for row,z in zip(W,dC)]
        ans = mm(elim(lift,p,True),A+dA,p)
        assert ans[:3] == V
        derivative = plus(mm(dL,V,p), mm(L,ans[3:],p),p=p)
        terms = [[0]*2 for _ in range(2)]
        for dM, left, right in [(dC,propagator,V), (dA,propagator,eye(2)),(dL,eye(2),V)]:
            for i,row in enumerate(dM):
                for k,v in enumerate(row):
                    if v:
                        outer = mm([[x[i]] for x in left],[right[k]],p)
                        terms = plus(terms,outer,v,p)
        assert terms == derivative

    # Entrywise tests of the commutator on products of matrix units.
    units_seen = 0
    for d in (2,3,4,5,6,9):
        h = d//2
        diag = eye(d)
        S = [[(i-j)*(i*j+i+j+2) for j in range(d)] for i in range(d)]
        T = [[(i-j)*(i+j+1)**2 for j in range(d)] for i in range(d)]
        left, right = plus(diag,S,-1,p), plus(diag,S,p=p)
        inv=elim(left,p,True)
        B=mm(inv,right,p)
        assert mm(tr(B),B,p)==diag
        dS=mm(mm(left,T,p),right,p)
        assert plus(dS,tr(dS),p=p)==[[0]*d for _ in range(d)]
        # dS here is twice the tangent in G.4. The inverse derivative
        # follows by solving (I-S) B' = dS (I+B).
        delta=mm(inv,mm(dS,plus(diag,B),p),p)
        assert delta==mm([[2*v for v in row] for row in T],B,p)
        for i,j,k,l in product(range(h),repeat=4):
            Z = [[0]*d for _ in range(d)]
            Y = [[0]*d for _ in range(d)]
            Z[i][h+j]=1
            Y[h+k][h+l]=1
            comm = plus(mm(Z,Y),mm(Y,Z),-1)
            assert sum(map(sum,comm)) == comm[i][h+l] == int(j == k)
            Z[h+j][i] = -1
            skew = plus(mm(Z,Y),mm(Y,Z),-1)
            assert [row[h:2*h] for row in skew[:h]]==[row[h:2*h] for row in comm[:h]]
            units_seen += 1
    print(f"OK  feedback and Cayley derivatives, {units_seen} ordinary and skew commutator restrictions")


def mixed_fibers_test(batch):
    # Make two subspaces mixing blocks and columns. Echelonization in opposite
    # orders gives their limits. Test the common compressions and right inverses.
    p = 1009
    sizes = (3,4,5)
    fibers = [(i,k) for i,h in enumerate(sizes) for k in range(batch*h)]
    weight = {f:(5*j+3) % len(fibers) for j,f in enumerate(fibers)}
    assert len(set(weight.values())) == len(fibers)
    total = batch*sum(h*h for h in sizes)
    def limits(sign,seed):
        order = sorted(fibers,key=lambda f:sign*weight[f])
        coords = [(f,j) for f in order for j in range(sizes[f[0]])]
        rows = []
        for k,(f,j) in enumerate(coords):
            i,v = f
            h = sizes[i]
            deficit = (v+2*i+seed+(sign<0)) % (h//2+1)
            if i == 0 and (v+seed) % h < 2 and sign == 1:
                deficit = h-1
            if j < h-deficit:
                rows.append([0]*k+[1]+[(7*k+11*v+t*t+3*t*seed+sign) % p
                                        for t in range(k+1,total)])
        for j in range(1,len(rows)):
            rows[j] = [(x+9*y)%p for x,y in zip(rows[j],rows[j-1])]
        idx = 0
        sub = {f:[] for f in fibers}
        for j,(f,_) in enumerate(coords):
            h = next((a for a in range(idx,len(rows)) if rows[a][j]),None)
            if h is None:
                continue
            rows[idx],rows[h]=rows[h],rows[idx]
            inv=pow(rows[idx][j],-1,p)
            piv=rows[idx]=[x*inv%p for x in rows[idx]]
            for k in range(idx+1,len(rows)):
                c=rows[k][j]
                rows[k]=[(x-c*y)%p for x,y in zip(rows[k],piv)]
            assert all(sign*(weight[g]-weight[f]) >= 0
                       for (g,_),x in zip(coords,piv) if x)
            sub[f].append([x for (g,_),x in zip(coords,piv) if f==g])
            idx+=1
        assert idx==len(rows)==sum(elim(B,p) for B in sub.values())
        return sub,total-idx
    def compress(i,fs,B,seed,a):
        h=sizes[i]
        for u in range(1,100):
            P = [[pow(u+seed+2*j+3,v,p) for v in range(h)] for j in range(a)]
            mats = {f:mm(P,tr(B[f][:a]),p) for f in fs}
            if all(elim(A,p)==a for A in mats.values()):
                break
        else:
            raise AssertionError("missing common projection")
        sections = {f:mm(tr(B[f][:a]),elim(mats[f],p,True),p) for f in fs}
        assert all(mm(P,U,p)==eye(a) for U in sections.values())
        return P,sections
    seen=0
    for seed in range(6):
        P,r=limits(1,seed)
        Q,t=limits(-1,seed)
        lost=0
        for i,h in enumerate(sizes):
            a=(h+1)//2
            good=[f for f in fibers if f[0]==i and min(len(P[f]),len(Q[f]))>=a]
            if len(good)<(batch*h+1)//2:
                lost+=batch*h*h
                continue
            if batch>1:
                a=h//2
            chosen = good[:batch*a]
            assert len(chosen)==batch*a
            L,Y=compress(i,chosen,P,seed,a)
            K,D=compress(i,chosen,Q,seed+7,a)
            for j,k in product(range(a),repeat=2):
                S = [[int((u,v)==(j,k)) for v in range(a)] for u in range(a)]
                Z=mm(mm(tr(K),S,p),L,p)
                for f in chosen:
                    assert mm(mm(tr(D[f]),Z,p),Y[f],p)==S
                    seen+=1
        assert 0 < lost <= 8*max(r,t)
    print(f"OK  batch {batch}, 6 mixed subspace pairs, opposite column limits and {seen} shared projections")


def rectangle_exponent_test():
    checks = 0
    for nu, den in product(range(26),range(1,9)):
        theta = Fraction(nu,den)
        k = 1+2*theta
        rect = (2*k+1)**2/(4*k)
        assert rect/2-1-theta == 1/(8*k)
        v = Fraction(1,2)
        assert v*v/(4*(v+theta)) == 1/(8*(1+2*theta))
        checks+=1
    for theta,ratio in [(0,Fraction(9,8)),(Fraction(1,2),Fraction(17,16)),(1,Fraction(25,24))]:
        assert 1+Fraction(1,8)/(1+2*theta)==ratio
    # Numerical margins in (G8) and (H5) after deleting small blocks.
    assert ((1-Fraction(1,2))/9-Fraction(8,1000))/4 >= Fraction(1,100)
    assert ((1-Fraction(1,100))/9-Fraction(8,1000)-Fraction(1,100))/9 >= Fraction(1,200)
    print(f"OK  {checks} rectangular exponent substitutions, rank budgets and example powers")


def group_test():
    p = 101
    groups = []
    # Standard representation of S3 in a nonorthogonal basis.
    perms = list(permutations(range(3)))
    def mul(g, h):
        return tuple(g[i] for i in h)
    def blocks(g):
        return [[[1]], [[perm_sign(g)]],
                [[int(g[j] == i)-int(g[2] == i) for j in (0, 1)] for i in (0, 1)]]
    groups.append(('S3', perms, mul, blocks))
    # Dihedral group of order eight, in rotation-reflection coordinates.
    def dihed(g, h):
        return ((g[0]+(-1)**g[1]*h[0]) % 4, (g[1]+h[1]) % 2)
    def dblocks(g):
        i, j = g
        M = [[1, 0], [0, (-1)**j]]
        for _ in range(i):
            M = mm([[0, -1], [1, 0]], M)
        return [[[(-1)**(a*i+b*j)]] for a, b in product(range(2), repeat=2)] + [M]
    groups.append(('D8', list(product(range(4), range(2))), dihed, dblocks))
    for name, G, law, reps in groups:
        n = len(G)
        index = {g:i for i, g in enumerate(G)}
        def rep(g):
            A = reps(g)
            B = [[1, 2], [3, 7]]
            A[-1] = mm(mm(elim(B, p, True), A[-1], p), B, p)
            return A
        dims = [len(X) for X in rep(G[0])]
        labels = [(l, i, j) for l, d in enumerate(dims)
                  for i, j in product(range(d), repeat=2)]
        assert len(labels) == n and sum(dims) < n
        F = [[rep(g)[a][i][j] % p for g in G] for a, i, j in labels]
        inv = elim(F, p, True)
        # Sandwich a third transform between an arbitrary prescription and
        # an inverse. The inverse direction uses the reversed product.
        def change(B):
            R = elim(B,p,True)
            def last(g):
                return mm(mm(B,rep(g)[-1],p),R,p)
            return F[:-4]+[[last(g)[i][j] for g in G] for i,j in product(range(2),repeat=2)]
        B1,B2,B3 = [[1,2],[2,5]], [[4,1],[3,2]], [[0,1],[-1,0]]
        W1,W2,W3 = map(change,(B1,B2,B3))
        target = change(mm(mm(B1,elim(B2,p,True),p),B3,p))
        assert mm(mm(W1,elim(W2,p,True),p),W3,p) == target
        assert mm(mm(elim(W3,p,True),W2,p),elim(W1,p,True),p) == elim(target,p,True)
        # Check the derivative in the coordinates of an actual full transform.
        Z = [[0,1],[0,0]]
        deriv = [[0]*n for _ in range(n)]
        for u,g in enumerate(G):
            M = rep(g)[-1]
            V = plus(mm(Z,M),mm(M,Z),-1,p)
            for i,j in product(range(2),repeat=2):
                deriv[labels.index((len(dims)-1,i,j))][u]=V[i][j]
        source=labels.index((len(dims)-1,1,1))
        dest=labels.index((len(dims)-1,0,1))
        assert mm(deriv,inv,p)[dest][source]==1
        # Direct inverse character trace, differentiated on the inverse group element.
        dual_deriv=[]
        for g in G:
            gi=next(y for y in G if law(g,y)==G[0])
            u=index[gi]
            dual_deriv.append([dims[a]*pow(n,-1,p)*deriv[labels.index((a,j,i))][u]%p
                               for a,i,j in labels])
        assert mm(F,dual_deriv,p)[dest][source]==p-1
        assert plus(mm(deriv,inv,p),mm(F,dual_deriv,p),p=p)==[[0]*n for _ in range(n)]
        # Distinct left and right block multipliers. Verify the inverse using
        # the trace formula, independently of the elimination of F.
        left = [[[3]] if d == 1 else [[1, 3], [2, 4]] for d in dims]
        right = [[[7]] if d == 1 else [[5, 2], [0, 1]] for d in dims]
        li, ri = ([elim(U, p, True) for U in multi] for multi in [left, right])
        def with_multipliers(g):
            return [mm(mm(L,X,p),R,p) for L,X,R in zip(left,rep(g),right)]
        def dual(g):
            inverse = next(x for x in G if law(x,g) == G[0])
            return [mm(mm(R,X,p),L,p) for L,X,R in zip(li,rep(inverse),ri)]
        H = [[with_multipliers(g)[a][i][j] for g in G] for a,i,j in labels]
        J = [[dims[a]*dual(g)[a][j][i]*pow(n,-1,p) % p for a,i,j in labels] for g in G]
        assert mm(H,J,p) == mm(J,H,p) == eye(n)
        words = []
        for h, g in enumerate(G):
            # Contract the representation legs after adjoining a common multiplicity.
            lift = [[F[labels.index((a, i, j))][h] if a == b and k == u else 0
                     for b, j, u in labels] for a, i, k in labels]
            L = mm(mm(inv, lift, p), F, p)
            assert L == [[int(x == law(g, y)) for y in G] for x in G]
            for y in G:
                words.append((h, h, index[law(g, y)], index[y]))
        for pair in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
            assert len({(w[pair[0]], w[pair[1]]) for w in words}) == (n if pair == (0, 1) else n*n)
            if pair != (0, 1):
                rest = [x for x in range(4) if x not in pair]
                check = [(u,v,(u+v) % n,(u+v) % n) for u,v in product(range(n),repeat=2)]
                assert len({(w[rest[0]], w[rest[1]]) for w in check}) == n*n
        for X, Y in product([-4, -1, 1, 4], [-3, -2, 2, 3]):
            proj = [-X+Y, -X-Y, X+Y, X-Y]
            best = max(proj[i]+proj[j] for i, j in [(0, 2),(0, 3),(1, 2),(1, 3),(2, 3)])
            assert best == 2*max(X, abs(Y))
        print("OK  regular lift, inverse with independent multipliers, two-port readings,", name)


def dense_test():
    # Two binary ideal vertices connected through a common equality check.
    # Z and R are doubled to keep the arithmetic integral.
    Z, R = [[1,1],[1,1]], [[1,-1],[-1,1]]
    assert plus(Z,R) == [[2,0],[0,2]]
    def dot(X,Y):
        return sum(a*b for row,col in zip(X,Y) for a,b in zip(row,col))
    assert dot(Z,R) == 0
    cross = [[0]*4 for _ in range(4)]
    samples = 0
    tail = [0,0,0]
    for j in permutations(range(2)):
        for signs in product([-1,1],repeat=2):
            P = [[signs[i]*int(j[i] == k) for k in range(2)] for i in range(2)]
            terms = [mm(mm(S,P),T) for S,T in product((Z,R), repeat=2)]
            samples += 1
            for a,b in product(range(4),repeat=2):
                cross[a][b] += dot(terms[a],terms[b])
            for t in range(3):
                S = [[0,0],[0,0]]
                for a,term in enumerate(terms):
                    if bin(a).count("1") > t:
                        S = plus(S,term)
                tail[t] += dot(S,S)
    assert cross == [[int(i==j)*8*samples for j in range(4)] for i in range(4)]
    assert [Fraction(t,32*samples) for t in tail] == [Fraction(3,4),Fraction(1,4),0]
    for r in (2,3,4,5):
        check = [a for a in product(range(r),repeat=4) if sum(a) % r == 0]
        for i in range(4):
            assert len({a[:i]+a[i+1:] for a in check}) == len(check) == r**3

    # The coefficient map M -> L_K(M) is isometric for orthonormal slices.
    # Use the two-dimensional representation slice and two mixed signals.
    # Each nonzero slice coefficient is +/-1/2. Check the entire Gram matrix.
    K = []
    for a,i,j in product(range(2),repeat=3):
        K.append([Fraction((-1)**(a*v),2)*int(v==w and i==x and j==y and k==l)
                  for v,x,k,w,y,l in product(range(2),repeat=6)])
    assert mm(K,tr(K)) == eye(8)
    # Off-diagonal subtractions in C.3 must preserve the QA position.
    I = eye(2)
    P = [[Fraction(1,2)]*2 for _ in range(2)]
    A = [[3,5],[2,1]]
    PA = mm(P,A)
    def tensor(seq):
        M = [[1]]
        for a in seq:
            M = kron(M,a)
        return M
    for i,j in permutations(range(3),2):
        actual = [PA if k==i else P for k in range(3)]
        sub = list(actual)
        sub[j] = I
        residual = list(actual)
        residual[j] = plus(P,I,-1)
        assert plus(tensor(actual),tensor(sub),-1) == tensor(residual)
        assert dot(tensor(residual),tensor(residual)) == prod(dot(A,A) for A in residual)
    print("OK  orthogonal boundary tail, complementary readings, mixed slices and projection residuals")


def normalized_orbit_test():
    # D.1 and D.6 modulo a prime where 2,3,7 have square roots.
    p = 337
    assert all(p % i for i in range(2,isqrt(p)+1))
    def invroot(r):
        return pow(next(i for i in range(p) if i*i % p == r),-1,p)
    root = next(i for i in range(2,p) if pow(i,7,p) == 1)
    def cyclic(N,z):
        return [[pow(z,i*j,p)*invroot(N) % p for j in range(N)] for i in range(N)]
    for N,g in [(2,p-1),(7,root)]:
        F = cyclic(N,g)
        X = [[i**2+2*i*j+5*j+7 for j in range(N)] for i in range(N)]
        # Check the exact mean under both index translations.
        coeff = sum(X[i][j]*pow(N*F[i][j],-1,p) for i,j in product(range(N),repeat=2)) % p
        for i,j in product(range(N),repeat=2):
            mean = sum(F[i][j]*pow(F[(i+a)%N][(j+b)%N],-1,p)*X[(i+a)%N][(j+b)%N]
                       for a,b in product(range(N),repeat=2))*pow(N*N,-1,p) % p
            assert mean == coeff*F[i][j]*pow(N,-1,p) % p
    O = [(1,2,4),(3,6,5)]
    E = [[invroot(3)*int(i in orb) for orb in O] for i in range(7)]
    assert mm(tr(E),E,p) == eye(2)
    F = cyclic(7,root)
    A = [[sum(F[o[0]][j] for j in r) % p for r in O] for o in O]
    assert mm(mm(tr(E),F,p),E,p) == A
    low = [[2,3],[4,7]]
    mix = cyclic(2,p-1)
    V = kron(mix,kron(eye(2),tr(low)))
    expand = kron(eye(2),kron(E,eye(2)))
    ambient = kron(mix,kron(F,eye(2)))
    pullback = mm(mm(mm(tr(V),tr(expand),p),ambient,p),expand,p)
    assert pullback == [[v % p for v in row] for row in kron(eye(2),kron(A,low))]
    print("OK  Fourier translation averages and normalized high/low orbit contraction")


@cache
def partitions(n, hi=None):
    if n == 0:
        return ((),)
    return tuple((i,)+tail for i in range(min(hi or n, n), 0, -1)
                 for tail in partitions(n-i, i))


def zpart(mu):
    return prod(k**m * factorial(m) for k, m in Counter(mu).items())


@cache
def block_count(sizes, cycles):
    # Coefficient of one ordered monomial in the product of power sums.
    if not cycles:
        return int(not sizes)
    k = cycles[0]
    ans = 0
    for j, b in enumerate(sizes):
        if b >= k:
            x = sizes[:j] + sizes[j+1:] + ((b-k,) if b > k else ())
            ans += block_count(tuple(sorted(x, reverse=True)), cycles[1:])
    return ans


@cache
def jt(lam):
    # Jacobi-Trudi expanded in the h-basis, using subsets of columns.
    r = len(lam)
    cur = {(0, ()): 1}
    for i, a in enumerate(lam):
        nxt = defaultdict(int)
        # Every later row vanishes on columns j < i+1-lam[i+1].
        # Discard a partial permutation leaving such a column unused.
        forced = (1 << max(0,i+1-lam[i+1]))-1 if i+1 < r else (1 << r)-1
        for (mask, parts), coeff in cur.items():
            for j in range(r):
                b = a-i+j
                if b < 0 or (mask >> j) & 1:
                    continue
                if forced & ~(mask | (1 << j)):
                    continue
                sign = (-1)**bin(mask >> j).count("1")
                key = tuple(sorted(parts + ((b,) if b else ()), reverse=True))
                nxt[mask | (1 << j), key] += sign*coeff
        cur = {k:v for k, v in nxt.items() if v}
    return {parts:c for (_, parts), c in cur.items()}


@cache
def char_table(n):
    P = partitions(n)
    return [[sum(c*block_count(h, mu) for h, c in jt(lam).items()) for mu in P] for lam in P]


def beads(lam, n):
    return frozenset(a-j for j, a in enumerate(lam+(0,)*(n-len(lam)), 1))


def moves(S, k, n):
    for a in S:
        b = a+k
        if -n <= b < n and b not in S:
            yield (S-{a}) | {b}, (-1)**sum(min(a, b) < x < max(a, b) for x in S)


def tent(r, c, x):
    return max(0, 2*r - abs(2*(x-c)+1))


def parity_check(n, P, X, Y, states, ids, energy, terms, shear, classes, scale):
    # Appendix I. Recompute both parity restrictions from the original
    # character values, retaining *all* sizes of nonfixed paired cubes.
    M = len(P)
    tau = [ids[frozenset(x for x in range(-n,n) if -1-x not in S)] for S in states]
    signs = [(-1)**(n-len(mu)) for mu in P]
    total = energy[0] + energy[tau[0]]
    for i, lam in enumerate(P):
        assert P[tau[i]] == tuple(sum(y >= j for y in lam) for j in range(1,lam[0]+1))
        assert X[tau[i]] == [s*x for s,x in zip(signs,X[i])]
        assert energy[i] + energy[tau[i]] == total
    f = sum(t == i for i,t in enumerate(tau))
    assert f*f <= isqrt(n)*M
    for s in [1,-1]:
        cols = [j for j in range(M) if signs[j] == s]
        rows = [i for i in range(M) if i < tau[i] or (s == 1 and tau[i] == i)]
        assert len(cols) == len(rows) == (M+s*f)//2
        Q = [[X[i][j] for j in cols] for i in rows]
        R = [[Y[j][i]*(1+(i!=tau[i])) for i in rows] for j in cols]
        assert mm(Q,R) == [[int(i == j)*scale for j in rows] for i in rows]
    key = {i:k for k,block in classes.items() for i,x in block}
    bits = {i:x for block in classes.values() for i,x in block}
    selected, low = [], []
    ties = active = largest = 0
    for (lo,mask), block in classes.items():
        mate = key[tau[lo]]
        assert mate[1] == mask
        for i,x in block:
            assert key[tau[i]] == mate and bits[tau[i]] == (x ^ mask)
        if (lo,mask) == mate:
            continue
        at = {x:i for i,x in block}
        center2 = energy[lo]+energy[at[mask]]
        if center2 > total or (center2 == total and lo > mate[0]):
            continue
        selected.extend(at.values())
        H = {x:i for x,i in at.items() if 2*energy[i] <= total}
        low.extend(H.values())
        ties += sum(2*energy[i] == total for i in H.values())
        active += int(mask != 0)
        largest = max(largest,len(block))
        walsh = {}
        for x,i in H.items():
            for y,j in H.items():
                w = sum(shear[i][l]*shear[j][l]*(-2)**bin(t).count("1") for l,t in block)
                walsh[x,y] = w*shear[i][lo]*shear[j][lo]
        for x,i in at.items():
            assert energy[i]+energy[at[x ^ mask]] == center2
            a = int(x not in H)
            for y in at:
                b = int(y not in H)
                phase = b*bin(x).count("1")+a*bin(y).count("1")+a*b*bin(mask).count("1")
                assert (-1)**phase * walsh[x ^ (a*mask), y ^ (b*mask)] == (-1)**bin(x & y).count("1")
    assert set(tau[i] for i in selected).isdisjoint(selected)
    for i in low:
        for j in selected:
            gain = energy[i]-energy[j]
            poly = {1:defaultdict(int), -1:defaultdict(int)}
            for h,x in enumerate(X[i]):
                if x and Y[h][j] and gain >= 0:
                    for d,c in terms[h].items():
                        if d <= gain:
                            poly[signs[h]][d] += 2*x*Y[h][j]*c
            for s in [1,-1]:
                assert not any(c for d,c in poly[s].items() if d < gain)
                assert poly[s][gain] == scale*shear[i][j]
    return ties, active, largest


def sn_test(n, r):
    P = partitions(n)
    M = len(P)
    X = char_table(n)
    z = [zpart(mu) for mu in P]
    assert mm(tr(X), X) == [[int(i == j)*z[j] for j in range(M)] for i in range(M)]
    assert prod(z) == prod(prod(mu) for mu in P)**2
    scale = factorial(n)
    Y = [[c*(scale//z[h]) for c in row] for h, row in enumerate(tr(X))]
    assert mm(X, Y) == [[int(i == j)*scale for j in range(M)] for i in range(M)]
    states = [beads(lam, n) for lam in P]
    ids = {S:j for j, S in enumerate(states)}
    assert len(ids) == M
    a, b = -r-1, r
    assert 2*r+1 <= n
    W = {-n:0}
    for x in range(-n, n):
        W[x+1] = W[x]+tent(r, a, x)-tent(r, b, x)
    energy = [sum(W[x] for x in s) for s in states]
    drops = []
    shear = eye(M)
    slots = []
    for t in range(1, r+1):
        k = 2*t
        sites = (a-t, a+t, b-t, b+t)
        slots.append(sites)
        winds = {x:W[x+k]-W[x] for x in range(-n, n+1-k)}
        high, low = max(winds.values()), min(winds.values())
        assert [x for x in winds if winds[x] == high] == [a-t]
        assert [x for x in winds if winds[x] == low] == [b-t]
        delta = high-low
        drops.append(delta)
        B = mm([[c*k*mu.count(k) for c, mu in zip(row, P)] for row in X], Y)
        T = [[0]*M for _ in P]
        for j, S in enumerate(states):
            col = [0]*M
            for S1, sign1 in moves(S, -k, n):
                for S2, sign2 in moves(S1, k, n):
                    col[ids[S2]] += sign1*sign2
            assert [row[j] for row in B] == [c*scale for c in col]
            for i, x in enumerate(col):
                if x:
                    assert energy[i]-energy[j] <= delta
                    if energy[i]-energy[j] == delta:
                        T[i][j] = x
            if tuple(int(x in S) for x in sites) == (1, 0, 0, 1):
                dest = ids[S ^ set(sites)]
                assert abs(T[dest][j]) == 1
            else:
                assert not any(row[j] for row in T)
        assert not any(map(any, mm(T, T)))
        shear = mm(plus(eye(M), T), shear)
    # Expand the single diagonal polynomial directly. Negative Laurent powers
    # must cancel in the whole table product, including all cross terms.
    terms = []
    for mu in P:
        poly = {0:1}
        for j, delta in enumerate(drops, 1):
            k = 2*j
            for _ in range(mu.count(k)):
                new = Counter(poly)
                for d, c in poly.items():
                    new[d+delta] += k*c
                poly = dict(new)
        terms.append(poly)
    for i, row in enumerate(X):
        for j in range(M):
            gain = energy[i]-energy[j]
            poly = defaultdict(int)
            if gain >= 0:
                for h, x in enumerate(row):
                    if x and Y[h][j]:
                        for d, c in terms[h].items():
                            if d <= gain:
                                poly[d] += x*c*Y[h][j]
            assert not any(c for d, c in poly.items() if d < gain)
            assert poly[gain] == scale*shear[i][j]
    # Independent block readout, sign removal, and Walsh synthesis.
    classes = defaultdict(list)
    for j, S in enumerate(states):
        base = S
        mask = bits = 0
        for t, sites in enumerate(slots):
            occ = tuple(int(x in S) for x in sites)
            if occ in ((1,0,0,1),(0,1,1,0)):
                mask |= 1 << t
                if occ[0] == 0:
                    bits |= 1 << t
                    base = base ^ set(sites)
        classes[ids[base], mask].append((j, bits))
    maxsize = 1
    for (lo, mask), block in classes.items():
        maxsize = max(maxsize, len(block))
        assert len(block) == 2**bin(mask).count("1")
        if n == 10 and r == 2 and P[lo] == (5,5):
            assert [P[i] for i, _ in sorted(block, key=lambda x:x[1])] == [
                (5,5), (5,3,1,1), (4,2,2,1,1), (2,2,2,2,2)]
        for i, x in block:
            assert abs(shear[i][lo]) == 1
            for j, y in block:
                assert shear[i][j]*shear[i][lo]*shear[j][lo] == int(y & x == y)
                walsh = sum(shear[i][l]*shear[j][l]*(-2)**bin(z).count("1") for l, z in block)
                assert walsh*shear[i][lo]*shear[j][lo] == (-1)**bin(x & y).count("1")
            assert sum(v != 0 for v in shear[i]) == 2**bin(x).count("1")
    parity = parity_check(n,P,X,Y,states,ids,energy,terms,shear,classes,scale)
    return M, maxsize, parity


def symmetric_tests():
    params = [(n, min(isqrt(n), (n-1)//2)) for n in range(3, 12)]
    params += [(10,2), (11,2), (12,2), (13,2), (18, 2)]
    results = []
    for n, r in params:
        results.append(sn_test(n, r))
        block_count.cache_clear()
        jt.cache_clear()
    assert max(x[1] for x in results) >= 4
    assert sum(x[2][0] for x in results) > 0 and sum(x[2][1] for x in results) > 0
    assert max(x[2][2] for x in results) >= 4
    # Check the two shears, cancellation of excess coordinates, and
    # the final Walsh contraction together on all retained dimensions.
    p = 101
    D, H = [[1,0],[0,10]], [[1,1],[1,-1]]
    assert mm(mm(mm(mm(D,H,p),D,p),H,p),D,p) == [[11,11],[11,p-11]]
    for k in range(1, 5):
        N = 2**k
        Z = [[int((i & j) == j) for j in range(N)] for i in range(N)]
        for keep in range(1, k+1):
            extra = (1 << (k-keep))-1
            wt = [bin(i >> (k-keep)).count("1") for i in range(N)]
            sgn = [(-1)**bin(i & extra).count("1") for i in range(N)]
            V = [[sgn[i]*x*sgn[j] for j,x in enumerate(row)] for i,row in enumerate(Z)]
            W = mm(Z, V, p)
            U = [[pow(2,wt[j]-wt[i],p)*x % p for j,x in enumerate(row)]
                 for i,row in enumerate(W)]
            target = [[Z[i][j]*int((i & extra) == (j & extra)) for j in range(N)]
                      for i in range(N)]
            assert U == target
            A = mm([[v*(-2)**wt[j] for j,v in enumerate(row)] for row in U], tr(U), p)
            assert A == [[int((i & extra) == (j & extra))*(-1)**wt[i & j] % p
                          for j in range(N)] for i in range(N)]
    # Finite signed-energy counting by arms and legs. Directly check
    # the coefficients at weights <= L in the charge-zero sector.
    L = 18
    c = Counter({(0,0):1})
    for j in range(L):
        for sign in [-1, 1]:
            c.update({(h+sign, u+2*j+1):a for (h,u), a in list(c.items()) if u+2*j+1 <= 2*L})
    for n in range(L+1):
        assert c[0, 2*n] == len(partitions(n))
    print("OK  S3 through S13 and S18 (r=2), all entries of the number operators, Laurent limits and Walsh blocks")
    print("OK  both class parities, compressed inverses, tied weights and Walsh completion")
    print("OK  equalizing up to 4 switches and charge-zero counts through weight 18")


def power_to_m(n, vector):
    # The mixed p_beta m_lambda states of E.2, merging equal states.
    cur = Counter({(mu, ()):x for mu,x in zip(partitions(n),vector) if x})
    for k in range(n,0,-1):
        for r in range(n//k,0,-1):
            for beta,lam in list(cur):
                if beta.count(k) != r:
                    continue
                c = cur.pop((beta,lam))
                assert beta[0] == k and (not lam or lam[-1] >= k)
                cur[beta[1:],lam+(k,)] += c*(lam.count(k)+1)
                for i in set(lam):
                    L = list(lam)
                    L.remove(i)
                    L.append(i+k)
                    key = (beta[1:],tuple(sorted(L,reverse=True)))
                    cur[key] += c*(1+lam.count(i+k))
    assert all(not beta for beta,_ in cur)
    return [cur[(),lam] for lam in partitions(n)]


def exterior_layers(sites, offset, D=1):
    if len(sites) <= 1:
        return []
    if offset is None:
        return [[(i,i+1)] for i in reversed(sites[:-1])]
    keep = [i for i in sites if (i-offset) % (2*D) == 0]
    A, B = [], []
    for i,j in zip(sites,sites[1:]):
        assert j-i == D
        (A if i in keep else B).append((i,j))
    return [A]+exterior_layers(keep,offset,2*D)+[B]


def exterior_step(data, pairs, n, weight):
    if not pairs:
        return data
    assert len(set(i for pair in pairs for i in pair)) == 2*len(pairs)
    skip = pairs[0][1]-pairs[0][0]
    width = max(1, isqrt(n)//skip)
    for start in range(0,len(pairs),width):
        out = Counter()
        for sites,c in data.items():
            if not c:
                continue
            active = [(i,j) for i,j in pairs if (i in sites) != (j in sites)]
            # Expand a chunk of the Boolean lattice transform. Sorting back
            # contributes the exterior sign, including for interleaving pairs.
            low = [(i,j) for i,j in active[start:start+width] if i in sites]
            for chosen in product((0,1),repeat=len(low)):
                shift = {i:j for (i,j),use in zip(low,chosen) if use}
                unsorted = tuple(shift.get(x,x) for x in sites)
                w = sum(unsorted)-len(sites)*(len(sites)-1)//2
                if w <= weight:
                    out[tuple(sorted(unsorted))] += c*(-1)**sum(chosen)*perm_sign(unsorted)
        data = out
    return data


def schur_to_h(n, vector, offset):
    # Descend on the remaining length. A site tuple encodes the top b
    # rows of an input determinant and the leftover is implicit.
    layers = [defaultdict(Counter) for i in range(n+1)]
    for lam,c in zip(partitions(n),vector):
        if c:
            layers[len(lam)][()][lam] = c
    for b in range(n-1,-1,-1):
        for alpha,initial in layers[b+1].items():
            m = n-sum(alpha)
            u = max(alpha, default=1)
            data = Counter()
            for lam,c in initial.items():
                assert len(lam) == b+1 and lam[-1] >= u and sum(lam) == m
                key = tuple(sorted(x+b-i-1 for i,x in enumerate(lam[:-1])))
                data[key] += c
            for pairs in exterior_layers(list(range(u,m+1)),offset) if b else ():
                data = exterior_step(data,pairs,n,m)
            for sites,c in data.items():
                mu = tuple(x-b+i+1 for i,x in enumerate(reversed(sites)))
                rem = m-sum(mu)
                assert rem >= 0 and (not mu or mu[-1] >= max(u,rem))
                new = tuple(sorted(alpha+((rem,) if rem else ()),reverse=True))
                layers[b][new][mu] += c
    return [layers[0][lam][()] for lam in partitions(n)]


def symmetric_algorithm_test():
    H = [[1,1],[1,-1]]
    assert mm(mm(mm(mm(H,[[1,0],[0,2]]),H),[[1,0],[0,-3]]),H) == [[6,0],[-10,8]]
    # Verify the complete one-particle factorization with several left
    # endpoints, both parities and all offsets in each test interval.
    for r in range(1,21):
        for offset in range(32):
            start = 1+r % 4
            sites = list(range(start,start+r))
            A = eye(r)
            for pairs in exterior_layers(sites,offset):
                for i,j in pairs:
                    A[j-start] = [x-y for x,y in zip(A[j-start],A[i-start])]
            assert A == [[int(i==j)-int(i==j+1) for j in range(r)] for i in range(r)]
    for n in range(1,12):
        P = partitions(n)
        M = len(P)
        V = [[block_count(lam,mu) for mu in P] for lam in P]
        U = [[jt(lam).get(nu,0) for lam in P] for nu in P]
        assert mm(tr(U),V) == char_table(n)
        v = [(-1)**i*(i*i+2) for i in range(M)]
        for x in eye(M) if n <= 8 else [v,v[::-1]]:
            expected_v = [sum(a*b for a,b in zip(row,x)) for row in V]
            expected_u = [sum(a*b for a,b in zip(row,x)) for row in U]
            assert power_to_m(n,x) == expected_v
            for offset in (None,0,1,3,6):
                assert schur_to_h(n,x,offset) == expected_u
        block_count.cache_clear()
        jt.cache_clear()
    print("OK  Schur and power-sum algorithms, 640 shift factorizations, full U^T V through S11")


@cache
def divisors(n):
    return tuple(i for i in range(1, n+1) if n % i == 0)


@cache
def units(m):
    return tuple(i for i in range(m) if gcd(m, i) == 1)


def orbits(m, q, xs=None):
    left = set(range(m) if xs is None else xs)
    ans = []
    while left:
        x = min(left)
        orbit = []
        while x in left:
            left.remove(x)
            orbit.append(x)
            x = q*x % m
        assert x == orbit[0]
        ans.append(tuple(orbit))
    return ans


def phi(m):
    return len(units(m))


def order(q, m):
    x = q % m
    t = 1
    while x != 1 % m:
        x = x*q % m
        t += 1
        assert t <= max(m, 1)
    return t


def prime_root(m):
    for mult in range(1, 500):
        p = m*mult+1
        if p <= 2 or not all(p % i for i in range(2, isqrt(p)+1)):
            continue
        primes = [d for d in divisors(p-1) if d > 1 and
                  all(d % i for i in range(2, isqrt(d)+1))]
        for g in range(2, p):
            if all(pow(g, (p-1)//r, p) != 1 for r in primes):
                return p, g
    raise AssertionError("no small field found")


@cache
def u_chars(m, q, p, congr=1):
    # Additive logarithms of the characters of U_m/<q>, lifted to U_m.
    mod = p-1
    K = {pow(q, j, m) for j in range(order(q, m))}
    assert all((x-1) % congr == 0 for x in K)
    group = [x for x in units(m) if (x-1) % congr == 0]
    out = [{x:0 for x in K}]
    for a in group:
        if a in K:
            continue
        k = next(t for t in range(1, m+1) if pow(a, t, m) in K)
        assert mod % k == 0
        images = {}
        for j in range(k):
            for x in K:
                images[x*pow(a, j, m) % m] = x, j
        assert len(images) == k*len(K)
        nxt = []
        for char in out:
            rhs = char[pow(a, k, m)]
            assert rhs % k == 0
            for i in range(k):
                y = rhs//k+i*(mod//k)
                nxt.append({z:(char[x]+j*y) % mod for z, (x, j) in images.items()})
        K, out = set(images), nxt
    assert len(out)*order(q, m) == len(group)
    return out


def orbit_kernel(q, d):
    Q = q**d - 1
    L = Q
    for a in divisors(Q):
        L = L*phi(a)//gcd(L, phi(a))
    p, gen = prime_root(L)
    zeta = pow(gen, (p-1)//Q, p)
    assert pow(zeta, Q, p) == 1
    assert all(pow(zeta, a, p) != 1 for a in divisors(Q) if a < Q)
    orb = orbits(Q, q)
    assert sum(phi(a)//order(q, a) for a in divisors(Q)) == len(orb)
    connections = 0
    for a in divisors(Q):
        X = units(a)
        O = orbits(a, q, X)
        chars = u_chars(a, q, p)
        change = [[pow(gen, c[o[0]], p) for c in chars] for o in O]
        assert elim(change, p) == len(O)
        for b in divisors(Q):
            Y = units(b)
            g = gcd(a*b, Q)
            f, c = a*b//g, Q//g
            assert a % f == b % f == 0 and gcd(c, f) == 1
            zf = pow(zeta, Q//f, p)
            actual = [[sum(pow(zeta, (Q//b)*y*(Q//a)*x, p) for x in o) % p
                       for o in O] for y in Y]
            eig = mm(actual, change, p)
            hits = 0
            for j, chi in enumerate(chars):
                factors = [D for D in u_chars(f, q, p)
                           if all(chi[x] == D[x % f] for x in X)]
                assert len(factors) <= 1
                if not factors:
                    assert all(row[j] == 0 for row in eig)
                    continue
                hits += 1
                D = factors[0]
                scale = (phi(a)//phi(f))*sum(pow(gen, D[x], p)*pow(zf, c*x, p)
                                             for x in units(f)) % p
                assert all(row[j] == scale*pow(gen, -D[y % f], p) % p
                           for y, row in zip(Y, eig))
            assert hits == phi(f)//order(q, f)
            connections += hits
    assert connections <= sum(phi(a*b//gcd(a*b, Q))
                              for a in divisors(Q) for b in divisors(Q))
    return connections


def affine_coset_test(q, d, u, s):
    """A.3. Check the monomial orbits, phases and the transpose diagonal."""
    Q = q**d-1
    assert (q-1) % u == 0 and 0 <= s < u
    k = gcd(s,u)
    U, S = u//k, s//k
    B = Q//k
    while gcd(B,U) > 1:
        B //= gcd(B,U)
    A = Q//(B*k)
    C = A//U
    assert Q//u == B*C and gcd(A,B) == 1
    p, g = prime_root(lcm(Q,C,phi(B)))
    z = pow(g, (p-1)//Q, p)
    za = pow(z, Q//A, p)
    C0 = [x for x in units(A) if (x-1) % U == 0]
    chars = u_chars(A,1,p,U)
    assert len(C0) == C == len(chars)
    vals = []
    for chi in chars:
        # The reduced input on the A-side is the multiplicative coset S*K.
        v = [sum(pow(g,chi[x],p)*pow(za,S*x*y,p) for x in C0) % p
             for y in range(C)]
        support = {i for i,w in enumerate(v) if w}
        assert support and {min(support)*x % C for x in C0} == support
        for y in range(C):
            for x in C0:
                t, j = divmod(x*y,C)
                assert (v[j]*pow(za,S*t*C,p)-v[y]*pow(g,-chi[x],p)) % p == 0
        vals.append(v)
    assert elim(vals,p) == C
    # Count the surviving (q,q)-invariant modes by the orbit coordinates.
    X = orbits(Q,q,range(s,Q,u))
    cnt = sum(C*phi(a)//lcm(order(q,A), order(q,a)) for a in divisors(B))
    assert len(X) == cnt
    Y = orbits(Q,q)
    pos = {y:i for i,o in enumerate(Y) for y in o}
    jump = [pos[(o[0]+Q//u) % Q] for o in Y]
    used = set()
    reps = []
    for i in range(len(Y)):
        if i in used:
            continue
        j, L = i, []
        while j not in used:
            used.add(j)
            L.append(j)
            j = jump[j]
        assert i == j
        compatible = (len(L)*s) % u == 0
        if compatible:
            reps.append(i)
        # The largest test checks all orbits and a deterministic submatrix.
        rows = X if Q <= 400 else X[:5]
        for o in rows:
            x = o[0]
            orig = sum(pow(z,Y[i][0]*y,p) for y in o) % p
            if not compatible:
                assert not orig
                continue
            rev = sum(pow(z,-r*s*(Q//u),p)*sum(pow(z,x*y,p) for y in Y[j])
                      for r,j in enumerate(L))
            assert (rev*len(o)-len(L)*len(Y[i])*orig) % p == 0
    assert len(reps) == cnt
    if Q <= 400:
        compressed = [[sum(pow(z,Y[i][0]*y,p) for y in o) % p for o in X] for i in reps]
        assert elim(compressed,p) == cnt
        # Check the CRT separation of the kernel on every pair of coordinates.
        zb = pow(z,Q//B,p)
        for x in range(s,Q,u):
            for y,w in product(range(C), range(B)):
                assert pow(z,x*(B*y+A*w),p) == (
                    pow(za,(x//k)*y,p)*pow(zb,(x//k)*w,p)) % p
    return cnt


def recovery_test(q, d):
    # Simultaneous shifted rows for all full orbits, no inversion on a missing orbit.
    Q = q**d - 1
    p, root = prime_root(Q)
    z = pow(root, (p-1)//Q, p)
    F = [[pow(z, x*y, p) for x in range(Q)] for y in range(Q)]
    orb = orbits(Q, q)
    good = [o for o in orb if len(o) == d]
    nbad = Q-d*len(good)
    badri = len(orb)-len(good)
    short = {x for o in orb if len(o) < d for x in o}
    orows = [[sum(F[y][x] for x in o) % p for o in good] for y in range(Q)]
    assert all(orows[y] == orows[o[0]] for o in orb for y in o)
    # Consecutive shifts make the sampling matrix Vandermonde on every good orbit.
    R = [[0]*Q for _ in range(Q)]
    for j, o in enumerate(good):
        V = [[F[i][x] for i in range(d)] for x in o]
        B = elim(V, p, True)
        for y in range(Q):
            for k, x in enumerate(o):
                assert sum(orows[(y+i) % Q][j]*B[i][k] for i in range(d)) % p == F[y][x]
                R[y][x] = sum(orows[(y+i) % Q][j]*B[i][k] for i in range(d)
                              if (y+i) % Q not in short) % p
    defect = elim(plus(F, R, -1), p)
    assert 0 < defect <= nbad + d*badri < Q
    return defect


def product_recovery():
    # Full two-coordinate interpolation in degrees 3 and 5 at q=2.
    # A global rotation would not suffice for arbitrary degree sets.
    q, d, e = 2, 3, 5
    u, v = q**d-1, q**e-1
    N = u*v
    p, g = prime_root(N)
    z = pow(g, (p-1)//N, p)
    roots = [pow(z,i,p) for i in range(N)]
    X = list(product(range(u), range(v)))
    F = [[roots[(v*x*a+u*y*b) % N] for x,y in X] for a,b in X]
    assert elim(F,p) == N
    orbs = [tuple(x*v+y for x,y in product(L,R))
            for L,R in product(orbits(u,q), orbits(v,q))]
    full = [o for o in orbs if len(o) == d*e]
    good = {x for o in full for x in o}
    assert len(good) == 180 and len(full) == 12
    shifts = list(product(range(d), range(e)))
    shifts_at = [[((a+i) % u)*v+(b+j) % v for i,j in shifts] for a,b in X]
    actual = [[0]*N for _ in range(N)]
    for o in full:
        V = [[F[i*v+j][x] for i,j in shifts] for x in o]
        C = elim(V,p,True)
        sums = [sum(row[x] for x in o) % p for row in F]
        assert all(sums[y] == sums[t[0]] for t in orbs for y in t)
        B = [[sums[t] for t in shifts_at[y]] for y in range(N)]
        assert mm(B,C,p) == [[row[x] for x in o] for row in F]
        M = mm([[sums[t] if t in good else 0 for t in row] for row in shifts_at],C,p)
        for y,row in enumerate(M):
            for x,val in zip(o,row):
                actual[y][x] = val
    r = elim(plus(F,actual,-1),p)
    bound = N-len(good)+len(shifts)*(len(orbs)-len(full))
    assert 0 < r <= bound == 172 < N
    print(f"OK  two degrees, 217 labels, 15 shifts, masked rank {r} <= {bound}")


def quotient_interpolation(q, degrees, t, z):
    # Element and dual quotients of A.2 in cyclic coordinates. Test the whole
    # rotation action, including factors whose degrees are not pairwise coprime.
    R = [q**j-1 for j in degrees]
    n, w = sum(degrees), prod(degrees)
    assert (q-1) % t == (q-1) % z == 0 and n*(q-1) % (t*z) == 0
    assert reduce(gcd, degrees) == 1
    W = list(product(*(range(d) for d in degrees)))
    def add(x,y):
        return tuple((a+b) % r for a,b,r in zip(x,y,R))
    def rot(x,k):
        return tuple(a*q**j % r for a,j,r in zip(x,k,R))
    def rep(x,b):
        return min(tuple((a+j*(r//b)) % r for a,r in zip(x,R)) for j in range(b))
    def free_orbits(u,b):
        X = {rep(x,b) for x in product(*(range(r) for r in R)) if sum(x) % u == 0}
        assert len(X)*u*b == prod(R)
        ans, small = [], []
        while X:
            x = next(iter(X))
            Y = {rot(x,k) for k in W}
            O = {rep(y,b) for y in Y}
            assert len(Y) == len(O) and O <= X
            assert (len(O) == w) == all(order(q,r//gcd(r,y)) == d
                                       for y,r,d in zip(x,R,degrees))
            X -= O
            (ans if len(O)==w else small).append(x)
        return sorted(ans), len(small)
    E, e_bad = free_orbits(t,z)
    F, f_bad = free_orbits(z,t)
    assert E and F and len(E)+e_bad == len(F)+f_bad
    # The compensating norm powers force triviality on the scalar subgroup.
    norm = [r//(q-1) for r in R]
    lift = {}
    for h in product(range(z),repeat=len(R)):
        lift[sum(x*y for x,y in zip(norm,h)) % z] = tuple(x*y for x,y in zip(norm,h))
    assert len(lift) == z
    shifted = [add(k, lift[-sum(k)%z]) for k in W]
    assert len({rep(v,t) for v in shifted}) == w and all(sum(v)%z == 0 for v in shifted)
    L = lcm(*R)
    p, g = prime_root(L)
    root = pow(g,(p-1)//L,p)
    def value(y,x):
        return pow(root,sum(a*b*(L//r) for a,b,r in zip(y,x,R)),p)
    checks = 0
    for x in E[:5]:
        O = [rot(x,k) for k in W]
        V = [[value(y,v) for y in shifted] for v in O]
        inv = elim(V,p,True)
        for y in F[:5]:
            assert all(value(rep(y,t),rep(v,z)) == value(y,v) for v in O)
            raw = [[value(y,v) for v in O]]
            a = [sum(value(add(y,h),v) for v in O) % p for h in shifted]
            assert mm([a],inv,p) == raw
            checks += 1
    return checks


def mixed_quotient_test(q, degrees, t, z):
    # Track both phase rules (A6) on every ordered orbit tuple throughout
    # the array calculation. Repeated-degree slots must remain symmetric
    # separately on the transformed and untransformed sides.
    assert sum(degrees)*(q-1) % (t*z) == 0
    R = [q**d-1 for d in degrees]
    O = [orbits(r,q) for r in R]
    rep = [{x:o[0] for o in L for x in o} for L in O]
    keys = list(product(*([o[0] for o in L] for L in O)))
    p,g = prime_root(lcm(*R))
    m = len(R)
    def shift(x,k,prefix,den,j=1):
        return tuple(rep[i][(a+j*(R[i]//den)) % R[i]] if (i<k) == prefix else a
                     for i,a in enumerate(x))
    def init(x):
        if sum(x) % t:
            return 0
        canonical = min(tuple(sorted(zip(degrees,shift(x,0,False,z,j)))) for j in range(z))
        return pow(g,1+sum((i+1)*a for i,(_,a) in enumerate(canonical)),p)
    cur = {x:init(x) for x in keys}
    assert any(cur.values())
    for k in range(m+1):
        for x,c in cur.items():
            assert cur[shift(x,k,False,z)] == c*pow(g,((p-1)//z)*sum(x[:k]),p) % p
            assert cur[shift(x,k,True,t)] == c*pow(g,-((p-1)//t)*sum(x[k:]),p) % p
            for i in range(m-1):
                if degrees[i] == degrees[i+1] and i+1 != k:
                    assert c == cur[x[:i]+(x[i+1],x[i])+x[i+2:]]
        if k == m:
            break
        root = pow(g,(p-1)//R[k],p)
        A = {(a[0],b[0]):sum(pow(root,a[0]*y,p) for y in b) % p
             for a in O[k] for b in O[k]}
        cur = {x:sum(A[x[k],o[0]]*cur[x[:k]+(o[0],)+x[k+1:]] for o in O[k]) % p
               for x in keys}
    assert any(cur.values()) and all(c == 0 for x,c in cur.items() if sum(x) % z)
    return len(keys)*(m+1)


def sym_power_test():
    # Ordered tensor words vs a mixed table with two separately sorted multisets.
    for L, m in [(2,4),(3,3),(4,2),(3,1)]:
        A = [[(i+2)**j for j in range(L)] for i in range(L)]
        occ = list(combinations_with_replacement(range(L), m))
        v = {x:(-1)**i*(i+2) for i, x in enumerate(occ)}
        cur = {((), x):v[x] for x in occ}
        steps = 0
        for h in range(m):
            nxt = {}
            for y in combinations_with_replacement(range(L), h):
                for x in combinations_with_replacement(range(L), m-h-1):
                    steps += 1
                    for j in range(L):
                        key = tuple(sorted(y+(j,))), x
                        val = sum(A[j][i]*cur[y, tuple(sorted(x+(i,)))] for i in range(L))
                        assert key not in nxt or nxt[key] == val
                        nxt[key] = val
            cur = nxt
        assert steps == comb(2*L+m-2, m-1)
        assert L*steps*2 <= m*(2**m)*len(occ)
        for y in occ:
            full = sum(v[tuple(sorted(w))]*prod(A[a][b] for a, b in zip(y, w))
                       for w in product(range(L), repeat=m))
            assert cur[y, ()] == full


def small_gl_tables():
    # GL_2(2) and GL_3(2) via the Green characteristic-map factors.
    # Work modulo 43, so 3rd and 7th roots of unity are available.
    p, gen = prime_root(42)
    assert p == 43
    def A(d):
        N = 2**d-1
        z = pow(gen, (p-1)//N, p)
        O = orbits(N, 2)
        return [[(-1)**(d-1)*sum(pow(z, t[0]*x, p) for x in o) % p for o in O] for t in O]
    def schur(n, order_parts):
        table = char_table(n)
        idx = [partitions(n).index(mu) for mu in order_parts]
        return [[row[k]*pow(zpart(partitions(n)[k]), -1, p) % p for k in idx] for row in table]
    # p1^2, p2, p1(degree 2). Class order 1, 2, 3.
    S2 = [r+[0] for r in schur(2, [(1,1),(2,)])] + [[0,0,1]]
    C2 = [[1,0,0]] + [[0]+row for row in A(2)]
    G2 = [[3,1,0],[-1,1,0],[0,0,1]]
    X2 = mm(mm(S2,C2,p),G2,p)
    assert sorted(X2) == sorted([[1,1,1],[1,p-1,1],[2,0,p-1]])
    # p1^3, p2*p1, p3, p1(degree 2)*p1, two degree 3 letters.
    # Class order 1, 2, 4, 3, 7A, 7B.
    S3 = [r+[0]*3 for r in schur(3, [(1,1,1),(2,1),(3,)])] + eye(6)[3:]
    C3 = eye(6)
    for idx, d in [([1,3],2),([2,4,5],3)]:
        U = A(d)
        for i, a in enumerate(idx):
            for j, b in enumerate(idx):
                C3[a][b] = U[i][j]
    G3 = [[21,5,1],[-7,1,1],[3,-1,1]]
    G3 = [r+[0]*3 for r in G3]+eye(6)[3:]
    X3 = mm(mm(S3,C3,p),G3,p)
    z = pow(gen, (p-1)//7, p)
    al = sum(pow(z, i, p) for i in (1,2,4)) % p
    be = (-1-al) % p
    assert (al*be-2) % p == 0
    expected = [[1,1,1,1,1,1],[3,-1,1,0,al,be],[3,-1,1,0,be,al],
                [6,2,0,0,-1,-1],[7,-1,-1,1,0,0],[8,0,0,-1,1,1]]
    assert sorted(X3) == sorted([[x % p for x in row] for row in expected])
    conj = [r[:4]+r[4:][::-1] for r in X3]
    assert mm(tr(conj), X3, p) == [[z*int(i == j) % p for j in range(6)]
                                 for i, z in enumerate([168,8,4,3,7,7])]


def quotient_tables():
    # GL_2(3) from symmetric powers and the degree-two orbit transform.
    # The two projective tables in this case belong to S4 and A4.
    p, gen = prime_root(24)
    z = pow(gen,(p-1)//8,p)
    O = [(0,), (4,), (1,3), (2,6), (5,7)]
    def full(w):
        V = [[0]*8 for _ in range(8)]
        # Positions 0,1 and 2,3 have repeated degree-one orbit; position
        # 4 has two distinct orbits; 5,6,7 each have one quadratic orbit.
        W = [(0,0),(1,1),(0,1)]
        for i,(a,b) in zip([0,2,4],W):
            for j,c in zip([0,2,4],W):
                V[i][j] = sum((-1)**(a*r+b*s) for r,s in set(permutations(c)))
        for i,a in zip([1,3,5,6,7],O):
            for j,b in zip([1,3,5,6,7],O):
                V[i][j] = -sum(pow(w,a[0]*r,p) for r in b)
        sch, green = eye(8), eye(8)
        for o in (0,2):
            for i,j in product(range(2),repeat=2):
                sch[o+i][o+j] = (-1)**(i*j)*pow(2,-1,p)
                green[o+i][o+j] = [[4,1],[-2,1]][i][j]
        return mm(mm(sch,V,p), green,p)
    X = full(z)
    conj = full(pow(z,-1,p))
    assert mm(tr(conj),X,p) == [[int(i == j)*v for j in range(8)]
                               for i,v in enumerate([48,6,48,6,4,8,8,8])]
    twist = [2,3,0,1,4,7,6,5]
    odd = {4,5,7}
    for i,j in product(range(8),repeat=2):
        assert X[twist[i]][j] == (-1)**(j in odd)*X[i][j] % p
        assert X[i][twist[j]] == (-1)**(i in odd)*X[i][j] % p
    # GL_2(3) modulo the center acts on four points. Compare with S4
    # computed independently via the Jacobi-Trudi determinant.
    classes = [(1,1,1,1),(3,1),(2,1,1),(4,),(2,2)]
    pgl = [[X[i][j] for j in [0,1,4,5,6]] for i in range(8) if i not in odd]
    s4 = [[row[partitions(4).index(t)] % p for t in classes] for row in char_table(4)]
    assert sorted(pgl) == sorted(s4)
    # The two order-three classes of A4 coalesce. Row 6 splits into two
    # one-dimensional characters interchanged by the ambient conjugation.
    w = pow(gen,(p-1)//3,p)
    A = [[1,1,1,1], [3,0,0,-1], [1,w,w*w,1], [1,w*w,w,1]]
    F = [[X[i][j]*pow((2 if i==6 else 1),-1,p) % p for j in (0,1,6)]
         for i in (0,1,6)]
    assert sorted(F[:2]) == sorted([[1,1,1],[3,0,p-1]])
    assert F[2] == [1, -pow(2,-1,p) % p, 1]
    for inp in eye(4)+[[1,2,5,11]]:
        y = [inp[0],inp[1]+inp[2],inp[3]]
        fixed = [sum(a*b for a,b in zip(row,y)) % p for row in F]
        if F[0][0] != 1:
            fixed[0],fixed[1] = fixed[1],fixed[0]
        h = (inp[1]-inp[2])*pow(2,-1,p) % p
        out = fixed[:2]+[(fixed[2]+(a[1]-a[2])*h) % p for a in A[2:]]
        assert out == [sum(v*x for v,x in zip(r,inp)) % p for r in A]
    # Direct class counts by conjugation in the matrix groups and quotients.
    det = lambda a: (a[0]*a[3]-a[1]*a[2]) % 3
    def multiply(a,b):
        return tuple((a[2*i]*b[j]+a[2*i+1]*b[j+2]) % 3 for i,j in product(range(2),repeat=2))
    def inverse(a):
        return tuple(det(a)*x % 3 for x in (a[3],-a[1],-a[2],a[0]))
    G = list(filter(det, product(range(3),repeat=4)))
    for spec,quot,expected in [(False,False,8),(True,False,7),(False,True,5),(True,True,4)]:
        L = [a for a in G if not spec or det(a) == 1]
        def rep(x):
            return min(x,tuple(-v % 3 for v in x)) if quot else x
        def orbit(x,K):
            return {rep(multiply(multiply(g,x),inverse(g))) for g in K}
        remaining = {rep(a) for a in L}
        classes, R = 0, 0
        while remaining:
            x = min(remaining)
            O1, O2 = orbit(x,L),orbit(x,G)
            assert O1 <= O2 and O1 <= remaining
            remaining -= O1
            classes += 1
            R += int(O1 != O2)
        assert classes == expected
        assert R == (4 if spec and not quot else 2 if spec else 0)
    print("OK  GL2(3) twists, central phases, PGL2(3)=S4, PSL2(3)=A4 and class splitting")


def counts_test():
    # Independent generating-series counts: rational canonical form, degree
    # orbit variables and the closed product. Also check the divisor sum.
    for q in [2,3,4,5,7]:
        L = 20
        orig, orb, simple = [1]+[0]*L, [1]+[0]*L, [1]+[0]*L
        I = {}
        def conv(A, f, d):
            return [sum(A[n-i*d]*f[i] for i in range(n//d+1)) for n in range(L+1)]
        for d in range(1, L+1):
            num = q**d-1-sum(h*I[h] for h in divisors(d) if h < d)
            assert num % d == 0
            I[d] = num//d
            B = sum(I[h] for h in divisors(d))
            assert d*B >= q**d-1 and d*B <= 3*q**d
            for k in range(d, L+1, d):
                orig = conv(orig, [comb(I[d]+m-1,m) for m in range(L//k+1)], k)
            orb = conv(orb, [comb(B+m-1,m) for m in range(L//d+1)], d)
            simple = conv(simple, [1]+[(q-1)*q**(i-1) for i in range(1,L//d+1)], d)
        assert orig == orb == simple
        assert all(q**n <= 2*v <= 8*q**n for n, v in enumerate(orig))
    for p in [2,3,5,7]:
        for a in range(1,6):
            S = sum(1 if i+j <= a else (p-1)*p**(i+j-a-1)
                    for i, j in product(range(a+1), repeat=2))
            assert S == a*(a+1)//2+sum(p**j for j in range(a+1))


def quotient_split_test():
    # High degrees and a GL_1 tail. Work in logarithms to compatible
    # primitive generators. Both the elements and the dual are additive.
    degrees = (2, 3, 5, 7)
    a, b = (-1,1,0,0), (0,0,3,-2)
    assert sum(i*j for i,j in zip(a,degrees)) == sum(i*j for i,j in zip(b,degrees)) == 1
    assert all(i*j == 0 for i,j in zip(a,b))
    W = list(product(*(range(d) for d in degrees)))
    for q,t,z in [(3,2,2),(4,3,3),(5,4,2),(5,2,4)]:
        m = q-1
        R = tuple(q**d-1 for d in degrees)
        n = sum(degrees)+1
        assert n*m % (t*z) == 0
        L = lcm(*R)
        def add(x,y,sign=1):
            return tuple((i+sign*j)%r for i,j,r in zip(x,y,R))
        def rot(x,k):
            return tuple(i*pow(q,j,r)%r for i,j,r in zip(x,k,R))
        def dot(x,y):
            return sum(i*j for i,j in zip(x,y))
        def pairing(x,y):
            return sum(i*j*(L//r) for i,j,r in zip(x,y,R))%L
        def embed(c,v):
            return tuple((c+i*v)*(r//m)%r for i,r in zip(b,R))
        def project(x):
            c = dot(a,x)%m
            return c,(sum(x)-(n-1)*c)%m
        def dual(l,h):
            return tuple((i*(l-(n-1)*h)+h)*(r//m)%r for i,r in zip(a,R))
        def dual_project(y):
            return sum(y)%m,dot(b,y)%m
        for c,v in product(range(m),repeat=2):
            assert project(embed(c,v)) == dual_project(dual(c,v)) == (c,v)
        # Enumerate the scalar and twist quotients independently.
        def small(u,w,weights,step):
            return sorted({min(tuple((x+j*s*(m//w))%m for x,s in zip(X,step))
                               for j in range(w)) for X in product(range(m),repeat=3)
                           if dot(X,weights)%u == 0})
        scalars, norms = (1,0,1), (n-1,1,1)
        inputs, outputs = small(t,z,norms,scalars), small(z,t,scalars,norms)
        size = m**3//(t*z)
        assert len(inputs) == len(outputs) == size
        # Count orbits meeting a single low label independently. A low
        # GL_1 class moves freely, so dividing this fiber by z is wrong.
        for labels,action,order_,index in [(inputs,scalars,z,t), (outputs,norms,t,z)]:
            for low in range(m):
                meeting = sum(any((Y[-1]+j*action[-1]*(m//order_))%m == low
                                  for j in range(order_)) for Y in labels)
                assert meeting == m*m//index
                assert meeting*order_ > meeting
        p,g = prime_root(m)
        root = pow(g,(p-1)//m,p)
        def table(sign):
            return [[pow(root,sign*dot(X,Y)%m,p) for X in inputs] for Y in outputs]
        assert mm(table(1),tr(table(-1)),p) == [[size*v%p for v in row] for row in eye(size)]
        # Remove the two fixed coordinates from a full orbit on each side.
        ones = (1,)*len(R)
        x = add(ones,embed(*project(ones)),-1)
        y = add(ones,dual(*dual_project(ones)),-1)
        assert project(x) == dual_project(y) == (0,0)
        assert len({rot(x,k) for k in W}) == len({rot(y,k) for k in W}) == len(W)
        for c,v,u in inputs:
            X = add(x,embed(c,v))
            for l,h,j in outputs:
                Y = add(y,dual(l,h))
                assert (sum(X)+u)%t == (sum(Y)+j)%z == 0
                for k in W:
                    direct = pairing(rot(X,k),Y)+u*j*(L//m)
                    split = pairing(rot(x,k),y)+(c*l+v*h+u*j)*(L//m)
                    assert (direct-split)%L == 0
    print("OK  fixed torus factors, rotated pairings and small quotient tables over q=3,4,5")


def main():
    numerical_margins()
    rigidity_test()
    time_test()
    basis_derivative_test()
    mixed_fibers_test(1)
    mixed_fibers_test(3)
    rectangle_exponent_test()
    group_test()
    dense_test()
    normalized_orbit_test()
    symmetric_tests()
    symmetric_algorithm_test()
    params = [(2,d) for d in range(1,7)]+[(3,d) for d in range(1,5)]+[(4,2),(4,3),(5,2)]
    edges = sum(orbit_kernel(q,d) for q,d in params)
    print(f"OK  {len(params)} cyclic orbit transforms, {edges} candidate frequency couplings")
    affine = [(3,2,2,1),(3,3,2,0),(3,3,2,1),(3,4,2,1),(5,2,4,1),(5,2,4,2),
              (7,2,6,3),(7,2,6,1),(4,4,3,1),(9,2,8,2),(3,8,2,1)]
    counts = [affine_coset_test(*case) for case in affine]
    print(f"OK  {len(affine)} prescribed cosets, compressed orders {counts}")
    defects = [recovery_test(q,d) for q,d in [(2,5),(2,6),(3,3),(4,3)]]
    print("OK  shifted orbit recovery and masked ranks", defects)
    product_recovery()
    tasks = [(3,[1,2,3],2,2),(3,[3,5],2,2),(5,[1,3],4,4),(3,[2,3,4],2,1)]
    pairs = sum(quotient_interpolation(*a) for a in tasks)
    print(f"OK  {len(tasks)} restricted tori, all orbit sizes and {pairs} corrected evaluations")
    settings = [(3,[1,1,2],2,2),(3,[1,2,3],2,2),(4,[1,2],3,3),
                (5,[1,1,2],4,4),(5,[1,3],4,4),(7,[1,2],6,3)]
    coords = sum(mixed_quotient_test(*a) for a in settings)
    print(f"OK  both mixed phase rules and symmetry on {coords} stage coordinates")
    sym_power_test()
    small_gl_tables()
    quotient_tables()
    quotient_split_test()
    counts_test()
    print("OK  mixed symmetric powers, GL2(2) and GL3(2) tables, three class counts and divisor sums")
    print("All finite checks passed. Asymptotic estimates and spectral inputs are analytic.")


if __name__ == '__main__':
    main()
