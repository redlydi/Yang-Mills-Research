"""Direct plaquette check of L3.16, C3.17, L3.18. Run python3 stationary.py."""
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    from check import I,O,A,V,plus,scale,shift,path,mul,bar,trace,dot,sqrt,sin,cos
from itertools import combinations
def sub(a,b): return plus(a,scale(b,-1))
def norm(x): return sqrt(dot(x,x))
def unit(x): return scale(x,1/norm(x))
def pair(y):
    assert norm(y)<=2.0000000001
    u=unit(y) if norm(y)>1.e-14 else I
    e=min(basis,key=lambda e:abs(dot(u,e)))
    d=scale(unit(sub(e,scale(u,dot(u,e)))),sqrt(max(0,1-dot(y,y)/4)))
    return (plus(scale(y,.5),d),sub(scale(y,.5),d))
def plaquettes(edge):
    x,i=edge
    return {path(y,min(i,j),max(i,j)) for j in A if i!=j for y in (x,shift(x,j,-1))}
def coefficient(edge,ps,U):
    return tuple(sum(trace(p,{**U,edge:b}) for p in ps) for b in basis)
def exp(d,t): return plus(scale(I,cos(t)),scale(d,sin(t)))
def check(h, stiff=False):
    U={}
    for i in A:
        js=[(i+j)%4 for j in (1,2,3)]
        for j,a in zip(js,(I,*pair(sub(scale(V[i],h),I)))):
            U[priv[i,j]]=a
    kappa={e:0 for e in priv.values()}
    if stiff:
        assert h==1
        for i in A:
            j=(i+1)%4
            kappa[priv[i,j]]=4
            for k in A:
                if k not in (i,j):
                    U[shift(shift(O,i),j,-1),k]=U[priv[k,j]]
    choices={}
    for (i,j),e in priv.items():
        x=shift(O,j,-1)
        patches=[(shift(x,j,-1),i)]+[(shift(shift(x,i),k,-1),k) for k in A if k not in (i,j)]
        outer=plaquettes(e)-internal
        fixed={p for p in outer if not set(p).intersection(patches)}
        assert len(outer)==5 and len(fixed)==2
        y=sub(plus(scale(U[e],kappa[e]),scale(V[i],-h/4)),coefficient(e,fixed,U))
        a=unit(y) if norm(y)>1e-14 else I
        for link,w in zip(patches,(a,*pair(sub(y,a)))):
            pp=[p for p in outer if link in p]
            assert len(pp)==1 and link not in choices
            # The map from the chosen link to the resulting staple is orthogonal.
            matrix=[coefficient(e,pp,{**U,link:b}) for b in basis]
            choices[link]=tuple(dot(col,w) for col in matrix)
    assert len(choices)==36
    U.update(choices)
    err=max(norm(sub(plus(coefficient(e,plaquettes(e)-internal,U),scale(V[i],h/4)),scale(U[e],kappa[e]))) for (i,j),e in priv.items())
    assert err<1e-12
    chosen=[priv[i,(i+1)%4] for i in A]
    assert all(not(plaquettes(e)&plaquettes(f)) for e,f in combinations(chosen,2))
    ps=internal.union(*(plaquettes(e) for e in chosen))
    d=unit((0.,2.,-3.,5.))
    s=sqrt(16-h*h)/4
    for sigma in (1,-1):
        q=[plus(scale(I,s*sigma),scale(v,h/4)) for v in V]
        K=4*s if stiff else 1
        def energy(t):
            W=U.copy()
            for i in A:
                W[O,i]=mul(exp(d,sigma*t*K),q[i])
                W[chosen[i]]=mul(exp(d,t),U[chosen[i]])
            return sum(trace(p,W) for p in ps)
        t=.0002
        d1=(energy(t)-energy(-t))/(2*t)
        d2=(energy(t)+energy(-t)-2*energy(0))/(t*t)
        pred= -h*h*K*K+8*s*K-4*sigma*s-sum(kappa.values())
        print("h=%.8g sign=%+d residual=%.2g d1=%.3g d2=%.8f expected=%.8f"%(h,sigma,err,d1,d2,pred))
        assert abs(d1)<1.e-6 and abs(d2-pred)<1.e-5
basis=[tuple(float(i==j) for j in A) for i in A]
priv={(i,j):(shift(O,j,-1),i) for i in A for j in A if i!=j}
internal=set().union(*(plaquettes((O,i)) for i in A))
assert len(internal)==18
for h in (.01,1.,sqrt(3)): check(h)
print("L3.18 with K=4s and sum(kappa)=16")
check(1.,stiff=True)
print("All assertions passed.")
