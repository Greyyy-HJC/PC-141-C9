"""Finite algebra checks for the Wilson estimates. Python 3.10+, no dependencies."""
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations
from math import factorial

if not __debug__:
    raise SystemExit("Use Python without -O or -OO.")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def matmul(x, y):
    return tuple(tuple(dot(row, col) for col in zip(*y)) for row in x)


def trace(x):
    return sum(x[i][i] for i in range(len(x)))


def power(x, n):
    a = tuple(tuple(int(i == j) for i in range(len(x))) for j in range(len(x)))
    for _ in range(n):
        a = matmul(a, x)
    return a


def transfers():
    # Two spatial test rows. Three states. T=I+J has eigenvalues 4,1,1.
    t = ((2, 1, 1), (1, 2, 1), (1, 1, 2))
    identity = power(t, 0)
    pi0 = ((Q(1, 3),)*3,)*3
    odd = (((0, 1, -2), (-1, 0, 3), (2, -3, 0)),
           ((0, 4, 2), (-4, 0, -1), (-2, 1, 0)))
    count = 0
    for M, pi in product((7, 8, 9, 10), (identity, pi0)):
        q = lambda n: matmul(pi, power(t, n))
        Z = trace(q(M))
        assert Z > 0
        def lag(h, a, b):
            if h == 0:
                val = sum(q(M-1)[j][i]*t[i][j]*a[i][j]*b[i][j]
                          for i, j in product(range(3), repeat=2))
            else:
                val = trace(matmul(matmul(matmul(q(M-h-1), a), power(t, h-1)), b))
            return Q(val, Z)
        N = (M-1)//2
        for h in range(1, 2*N):
            A, B, C, D = [lag(h, a, b) for a, b in product(odd, repeat=2)]
            assert A <= 0 and D <= 0 and A*D >= B*C and B == C
            count += 1
        for a in odd:
            assert sum(-lag(h, a, a) for h in range(1, N)) <= lag(0, a, a)
        # Enumerate the marginal of an entire block independently of the lag formula.
        rows = [tuple(tuple((j-2)*u + (-1)**j*v for u, v in zip(x, y))
                      for x, y in zip(*odd)) for j in range(N)]
        total = sq = 0
        tail = q(M-N)
        for path in product(range(3), repeat=N+1):
            weight = tail[path[-1]][path[0]]
            value = 0
            for j, (x, y) in enumerate(zip(path, path[1:])):
                weight *= t[x][y]
                value += Q(rows[j][x][y], t[x][y])
            total += weight
            sq += weight*value**2
        diag = sum(lag(0, a, a) for a in rows)
        cross = sum(lag(j-i, rows[i], rows[j]) for i in range(N) for j in range(i+1, N))
        assert total == Z and sq/Z == diag+2*cross and sq/Z <= 3*diag
    print(f"Transfer tests: {count} signed lag matrices, 8 enumerated blocks, both parities.")


def edge(x, axis, sign):
    y = list(x)
    y[axis] += sign
    y = tuple(y)
    return y, (x if sign > 0 else y, axis, sign)


def route(x):
    y, path = (0,)*4, []
    for i, v in enumerate(x):
        for _ in range(abs(v)):
            y, e = edge(y, i, 1 if v > 0 else -1)
            path.append(e)
    assert y == x
    return path


def inverse(path):
    return [(x, i, -sgn) for x, i, sgn in reversed(path)]


def reduce_path(path):
    word = []
    for e in path:
        if word and word[-1] == (e[0], e[1], -e[2]):
            word.pop()
        else:
            word.append(e)
    return word


def trees():
    count = neg = 0
    for x in product(range(-2, 3), repeat=4):
        path = route(x)
        for k, (z, i, sig) in enumerate(path):
            tail = z if sig == 1 else edge(z, i, 1)[0]
            assert route(tail) == path[:k]
            assert (z, i) not in [e[:2] for e in route(tail)]
            neg += int(sig < 0)
        for i in range(4):
            y, e = edge(x, i, 1)
            word = reduce_path(path+[e]+inverse(route(y)))
            # The ordered-tree edges give the identity, exactly in both orientations.
            assert (not word) == (not any(x[i+1:]))
            count += 1
    for perm in permutations(range(4), 3):
        i, j, k = perm
        def walk(axes):
            pos, w = (0,)*4, []
            for axis in axes:
                pos, e = edge(pos, axis, 1)
                w.append(e)
            return w
        def changes(chain):
            w, faces = [], defaultdict(int)
            for a, b in zip(chain, chain[1:]):
                w.extend(walk(a)+inverse(walk(b)))
                m = next(j for j in range(3) if a[j] != b[j])
                assert a[m:m+2] == tuple(reversed(b[m:m+2]))
                faces[(a[:m], a[m:m+2])] += 1
            return reduce_path(w), faces
        a, f = changes(((i,j,k), (j,i,k), (j,k,i), (k,j,i)))
        b, g = changes(((i,j,k), (i,k,j), (k,i,j), (k,j,i)))
        assert a == b and len(f) == len(g) == 3 and not (set(f) & set(g))
        for axis, pair, sign in ((i,(j,k),-1), (j,(i,k),1), (k,(i,j),-1)):
            assert f[((axis,),pair)]-g[((axis,),pair)] == sign
            assert f[((),pair)]-g[((),pair)] == -sign
    print(f"Tree tests: {count} lifted edges, {neg} negative steps, 24 cell chains.")


def plus(a, b, k=1):
    out = [0]*max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += k*v
    return out


def times(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def filt(r):
    # a,b represent consecutive Chebyshev polynomials in 1-lambda/8.
    a, b = [1], [1, Q(-1,8)]
    for _ in range(1, r):
        a, b = b, plus(times([2, Q(-1,4)], b), a, -1)
    f = [-8*x/(r*r) for x in b[1:]]
    f = times(f, f)
    return times(f, f)


def filters():
    for r in (1, 2, 4, 8, 16):
        p, q = filt(r), filt(2*r)
        assert p[0] == q[0] == 1 and len(p) == 4*(r-1)+1
        g = plus(p, q, -1)[1:]
        assert plus(times(p,p),times(q,q),-1) == [0]+times(g,plus(p,q))
        for lam in map(Q, (0, 1, 4, 8, 12, 15, 16)):
            val = sum(a*lam**j for j, a in enumerate(p))
            assert 0 <= val <= 1
    # Constant Fourier coefficients via the exact moments of independent
    # lambda_j = 2 - 2 cos k_j. Check the diagonal dd* factor on each power.
    from math import comb
    moments = [Q(comb(2*j,j), factorial(j)) for j in range(34)]
    quad = times(times(moments,moments),times(moments,moments))
    shifted = [(j+1)*moments[j+1] for j in range(33)]
    slot = times(times(shifted,moments),times(moments,moments))
    for j in range(33):
        assert 2*slot[j]*factorial(j) == quad[j+1]*factorial(j+1)/2
    assert Q(17,6)/4 < 1 and Q(2,7)*Q(3,2) + Q(4,7) == 1
    print("Filter tests: 5 polynomial telescopes, 35 edge values, 33 Fourier moments.")


def colors():
    # Integer pairs for Gaussian integers throughout. The generators below
    # are unnormalized. Their squared norms are 2,...,2,6.
    def tr3(a,b,c):
        re = im = 0
        for i,j,k in product(range(3), repeat=3):
            x,y = a.get((i,j),(0,0))
            u,v = b.get((j,k),(0,0))
            w,z = c.get((k,i),(0,0))
            re += (x*u-y*v)*w - (x*v+y*u)*z
            im += (x*u-y*v)*z + (x*v+y*u)*w
        return re, im
    base = []
    for i,j in ((0,1),(0,2),(1,2)):
        base.extend([{(i,j):(1,0),(j,i):(1,0)}, {(i,j):(0,-1),(j,i):(0,1)}])
    base += [{(0,0):(1,0),(1,1):(-1,0)}, {(0,0):(1,0),(1,1):(1,0),(2,2):(-2,0)}]
    d = [2]*7+[6]
    id3 = {(i,i):(1,0) for i in range(3)}
    for i,j in product(range(8), repeat=2):
        assert tr3(base[i], base[j], id3) == (d[i]*int(i==j),0)
    cubic = 0
    for k,c in enumerate(base):
        assert sum(Q(tr3(a,a,c)[0],d[i]) for i,a in enumerate(base)) == 0
        for i,j in product(range(8),repeat=2):
            v = tr3(base[i],base[j],c)[0]
            cubic += Q(v*v, d[i]*d[j]*d[k])
    assert cubic == Q(20,3) and 6*cubic/18**2 == Q(10,81)
    assert Q(2*8,6**2) == Q(4,9)
    for dA, denom in ((8,28),(12,42)):
        assert Q(2,7*dA) == Q(1,denom)
    print(f"SU(3) contractions: D^2={cubic}, even=4/9, odd=10/81, windows 1/28 and 1/42.")


if __name__ == '__main__':
    transfers()
    trees()
    filters()
    colors()
    print("All finite checks passed. Infinite-volume and asymptotic steps require proof review.")
