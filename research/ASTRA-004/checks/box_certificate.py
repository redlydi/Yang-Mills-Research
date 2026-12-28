"""Rational certificate for the finite scale crossing in T4.10. Python 3."""
from fractions import Fraction as Q

def log1p_bounds(x):
    # Taylor with an absolute geometric remainder, valid on both sides.
    assert abs(x) <= Q(1, 10)
    p = sum((-1)**(j+1) * x**j / j for j in range(1, 9))
    err = abs(x)**9 / (9 * (1-abs(x)))
    return p-err, p+err

def d_bounds(r):
    a,b = log1p_bounds(r)
    c,d = log1p_bounds(r*r)
    return a-d/2,b-c/2

def entropy_upper(r):
    # log 2 = 2 atanh(1/3)
    y = Q(1,3)
    log2_hi = 2*(sum(y**j/j for j in range(1,24,2)) + y**25/(25*(1-y*y)))
    b = 5*log2_hi - log1p_bounds(32*r-1)[0]
    assert 0 < b < 4
    return log1p_bounds(r*r)[1]+2*b*r*r/(1+r*r)

def pow_upper(r, j):
    # Find upper endpoint for r^(j/200) by integer comparisons.
    a,b = 0,10**11
    c = r.numerator**j * b**200
    den = r.denominator**j
    while b-a>1:
        mid=(a+b)//2
        if mid**200 * den >= c:
            b=mid
        else:
            a=mid
    assert b**200 * den >= c
    return Q(b,10**11)

def comparison(r, H, j):
    v=Q(j,200)
    return (v**3*log1p_bounds(pow_upper(r,j))[1]
            -v**4*log1p_bounds(r*r)[0]/2 + (v**4-1)*H/2)

def certify():
    levels=[3230,3227,3223,3218,3212,3204,3194,3181,3164,3142,3114,3078,3032,2980]
    rs=[Q(x,100000) for x in levels]
    assert 2*d_bounds(rs[0])[0] > Q(1,16)
    assert 2*d_bounds(rs[-1])[1] < Q(58,1000)
    assert Q(121,100)**(len(rs)-1) < 12
    margins=[]
    for r,goal in zip(rs,rs[1:]):
        R=r+Q(12,100000)
        cap=r+Q(14,100000)
        H=entropy_upper(cap)
        assert Q(29,1000) < r < R < cap < Q(33,1000)
        assert d_bounds(cap)[1] < Q(33,1000) and H < Q(1,100)
        assert d_bounds(R)[1]+4*Q(38,1000)/100000 < d_bounds(cap)[0]
        rows=[comparison(r,H,j) for j in range(200,243)]
        # |g''| < 3, |g'| < 1 on [1,1.21].
        inside=d_bounds(R)[0]-max(rows)-Q(3,8*200**2)
        endpoint=d_bounds(goal)[0]-rows[-1]-Q(1,100000)
        assert inside>0 and endpoint>0
        margins.append((inside,endpoint))
    print("13 scale steps, 559 rational nodes verified.")
    print("Certified slack in millionths (floor):",*[int(min(col)*10**6) for col in zip(*margins)])

if __name__=="__main__":
    certify()
