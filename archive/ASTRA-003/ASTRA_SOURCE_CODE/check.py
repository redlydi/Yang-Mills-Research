"""Run with python3 check.py. Finite checks only. Python standard library."""
from itertools import combinations, product
from math import cos, sin, sqrt, fsum
from fractions import Fraction as Q
import platform

def dot(a,b): return fsum(x*y for x,y in zip(a,b))
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(a,t): return tuple(t*x for x in a)
def bar(a): return (a[0],-a[1],-a[2],-a[3])
def mul(a,b):
    s,x,y,z=a
    t,u,v,w=b
    return (s*t-x*u-y*v-z*w,s*u+t*x+y*w-z*v,s*v+t*y+z*u-x*w,s*w+t*z+x*v-y*u)
def shift(x,i,n=1): return tuple(c+n*(j==i) for j,c in enumerate(x))
def path(x,i,j): return ((x,i),(shift(x,i),j),(shift(x,j),i),(x,j))
def trace(p,U):
    a,b,c,d=(U.get(e,I) for e in p)
    return dot(mul(a,b),mul(d,c))

I=(1.,0.,0.,0.)
O=(0,0,0,0)
A=range(4)
V=[(0.,x/sqrt(3),y/sqrt(3),z/sqrt(3)) for x,y,z in product((-1,1),repeat=3) if x*y*z==1]
h=.01
alpha,gamma=13*h/36,h/9
anchors={}
for i in A:
    a=plus(scale(V[i],h),scale(I,-1))
    w=(0.,V[i][2]*sqrt(1.5),-V[i][1]*sqrt(1.5),0.)
    v=scale(w,sqrt(1-dot(a,a)/4))
    triple=(I,plus(scale(a,.5),v),plus(scale(a,.5),scale(v,-1)))
    for j,t in zip((j for j in A if i!=j),triple):
        assert abs(dot(t,t)-1)<1e-14
        anchors[shift(O,j,-1),i]=t
print("Python",platform.python_version(),"binary64")
print("exact barrier upper =", (Q(8,3)+Q(4,3)*Q(11,100)**2)/(4*(1-Q(1,100))))
print("exact trial lower =",Q(13,18)-Q(2197,69984)*Q(1,100)**2)
assert (Q(8,3)+Q(4,3)*Q(11,100)**2)/(4*(1-Q(1,100)))<Q(68,100)
assert Q(13,18)-Q(2197,69984)*Q(1,100)**2>Q(72,100)
for n in (1,2,3,5,8):
    inside=lambda x: all(0<=i<n for i in x)
    core={(O,i) for i in A}
    if n>=2: core.update((shift(O,i),l) for i in A for l in A)
    sites=[O]+([shift(O,i) for i in A] if n>=2 else [])
    priv={(shift(x,j,-1),l) for x in sites for j in A if not x[j] for l in A if l!=j}
    hist={p:0 for p in priv}
    touches=[]
    for x in product(range(-1,n),repeat=4):
        for i,j in combinations(A,2):
            p=path(x,i,j)
            if set(p)&core: touches.append(p)
            free=sum(inside(z) for z,_ in p)
            if free:
                for e in priv.intersection(p):
                    hist[e]+=1
                    assert free==1 and set(p)&core
    assert set(hist.values())=={1}
    assert (len(core),len(touches),len(priv))==((4,18,12) if n==1 else (20,78,48))
    scores=[]
    for sign in (-1,1):
        U=anchors.copy()
        for i in A:
            q=plus(scale(I,sign*cos(alpha)),scale(V[i],sin(alpha)))
            U[O,i]=q
            if n>=2:
                p=plus(scale(I,sign*cos(alpha-gamma)),scale(V[i],sin(alpha-gamma)))
                for l in A: U[shift(O,i),l]=mul(bar(q),p)
        W=fsum(trace(p,U) for p in touches)-(len(touches)-12)
        exact=4*h*sin(alpha)-8*sin(alpha-(gamma if n>=2 else 0))**2
        if n>=2: exact-=36*(1-cos(gamma))
        assert abs(W-exact)<1e-12
        if n>=2: assert W>.72*h*h
        scores.append(round(W/h**2,9))
    print("n =",n,"core,plaquettes,private =",len(core),len(touches),len(priv),"W/h^2 =",scores)
print("All assertions passed. The n=1 line uses the same alpha solely to test geometry.")
