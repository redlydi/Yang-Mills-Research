"""Exact certificate of the simultaneous variations in RECTANGLE.md (SymPy)."""
from itertools import combinations
import sympy as sp

Q = sp.Rational
a, b = sp.symbols("a b", real=True)
t, m = Q(3, 4), sp.sqrt(7)/4
A, C, k = 4*m/5, Q(29, 100), Q(4, 3)
lower, upper = Q(3, 20), Q(17, 50)
basis = [sp.eye(3).col(i) for i in range(3)]
w = sp.Matrix([a, b, 0])
v = [basis[0], w, -basis[0], -w]
q = [t*x+m*basis[2] for x in v]
zero = sp.zeros(3, 1)


def red(x):
    return sp.rem(sp.expand(x), b*b + a*a - 1, b)


def sq(x):
    return x.dot(x)


def mid(y):
    return sum(sq(z) for z in y)/2


def row_bound(y):
    acc = 0
    for u, z in combinations(y, 2):
        l = mid([x-r for x, r in zip(u, z)])
        c = sum((x.cross(r) for x, r in zip(u, z)), zero)/2
        value = red(red(l)**2 + 4*sum(red(s)**2 for s in c))
        assert not value.has(b)
        num, den = sp.fraction(value.subs(a, 0))
        assert num >= 0 and den > 0
        # sqrt(x) <= (r + x/r)/2 for any r > 0, even when x vanishes.
        root = sp.integer_nthroot(int(num*10**8//den), 2)[0]
        r = Q(root+1, 10000)
        acc += (r + value/r)/2
    return acc


idx = range(4)
edges = list(combinations(idx, 2))
Y = [[] for _ in idx]
Z = [[[] for _ in idx] for _ in idx]
interior = 0
cross_term = 0
for d in basis[:2]:
    x = [d-(1-A*m)*d.dot(z)*z-A*t*d.dot(z)*basis[2] for z in v]
    r = [C*d.cross(z)[2] for z in v]
    assert sum(r) == 0
    assert all(red(q[i].dot(x[i])) == 0 for i in idx)
    interior += (4*sum(sq(x[i])+r[i]**2 for i in idx)-sq(sum(x, zero)))/2
    for i in idx:
        Y[i].append(-x[i].cross(v[i])-r[i]*v[i])
    ortho = 0
    for i, j in edges:
        F = q[j].cross(x[i])-q[i].cross(x[j])+r[i]*q[j]-r[j]*q[i]
        U = (k if j-i == 2 else sp.Integer(1))*F
        Z[i][j].append(U)
        Z[j][i].append(-U)
        ortho += (q[j]-q[i]).dot(U)
        cross_term += F.dot(U)/2
    assert red(ortho) == 0

norm_low = 3*sum(mid(z) for z in Y)
price_low = (3+t)*norm_low + sum(row_bound([Y[i] for i in idx if i != j]) for j in idx)
price_up = sum((Q(3, 2)+q[i].dot(q[j]))*mid(Z[i][j]) for i, j in edges)
price_up += sum(row_bound([Z[i][j] for j in idx if i != j]) for i in idx)/4
gain = red(-interior + 2*lower*norm_low - lower**2*price_low
           + 2*upper*cross_term - upper**2*price_up)
p = sp.Poly(gain, a, extension=sp.sqrt(7))
assert all(i % 2 == 0 for (i,), coeff in p.terms())
print("Coefficients rounded downward in millionths, in ascending degree:")
print([int(sp.floor(p.nth(i)*10**6)) for i in range(0, p.degree()+1, 2)])
assert p.degree() == 6
for j, n in enumerate((24104, 2452385, 52761, -2069)):
    diff = sp.expand(p.nth(2*j) * 10**6 - n)
    slope = diff.coeff(sp.sqrt(7))
    base = sp.expand(diff - slope * sp.sqrt(7))
    assert slope.is_Rational and base.is_Rational
    if slope >= 0:
        assert base >= 0 or 7*slope**2 >= base**2
    else:
        assert base >= 0 and base**2 >= 7*slope**2
print("Lower bounds confirmed by rational squaring.")
