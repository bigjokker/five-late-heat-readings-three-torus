"""Independent finite check using a different fixed point map, cofactors and Arb.

The spectral gap and first small box are proved in the text. This check
replaces the angle identity and numerical derivative iteration by direct
elimination, interval power series and linear solves.
"""
from flint import arb, arb_series, ctx
from itertools import permutations
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("assertions are required")
ctx.prec = 300
ctx.cap = 2
weights = (0, 1, 2, 3, 4, 7)

def det(M):
    n = len(M)
    result = 0
    for p in permutations(range(n)):
        inv = sum(y>x for i,x in enumerate(p) for y in p[:i])
        result += (-1)**inv * prod(row[i] for row,i in zip(M,p))
    return result

def exact(kind):
    h = F(1, 1024)
    if kind == "A":
        cols = [(1, l, l*(l-1), h**l, l*h**l) for l in weights]
    else:
        cols = [(1, F(31,32)**l, F(15,16)**l, h**l, (h*F(31,32))**l)
                for l in weights]
    cof = [(-1)**(i+1)*det([a for j,a in enumerate(cols) if j!=i])
           for i in range(6)]
    assert cof[-1]
    g = [F(x,cof[-1]) for x in cof[:-1]]
    assert all(sum(row[i]*x for i,x in enumerate(g))+row[-1] == 0
               for row in zip(*cols))
    for j in range(5):
        z = sum(abs(det([r[:i]+r[i+1:] for l,r in enumerate(cols[:-1])
                          if l!=j])) for i in range(5))
        assert z < 10**20*abs(cof[j])
    w,v,Y,u,X = g
    assert w<0<v and Y<0<u and X<0
    assert max(abs(x)*F(1,32)**(7-n) for x,n in zip(g,weights)) < F(1,2000)
    assert abs(u/X)<F(8,5) and abs(w/Y)<F(1024,10**6)
    return g

def ar(a):
    return arb(a.numerator)/a.denominator

def step(d, c, coeff, rt, i=None):
    data = d if i is None else [arb_series([x,int(i==j)],prec=2) for j,x in enumerate(d)]
    fu,fw,fx,fy,y,a,b = data
    E = arb(0,arb("1.1e-60"))
    if i is not None: E = arb_series([E,E],prec=2)
    w,v,Y,u,X = coeff
    x = y * rt
    k,j = x*(u/X),x*x*(w/Y)
    U,W = fu*c*u*x**4,fw*c*w*x**7
    R,P = fx*c*X*x**3,fy*Y*x**5
    pv,pw = (1-(1-a*a)*P*P).sqrt(),(1-(1-a*a)*W*W).sqrt()
    qv,qu = c*(1-(1-b*b)*R*R).sqrt(),(1-(1-b*b)*U*U).sqrt()
    M,N = pv+a*P,qv+b*R
    C,D = pw+(a*pv-(1-a*a)*P)*W/M, qu+(b*qv-(1-b*b)*R)*U/N
    z = M*N*C*D
    tail = E/z
    fxden = 1-tail-k*qv*M*(1-tail)
    fyden = 1-tail-j*pv*N*(1-tail)
    return [c*(z-E), c*(z-E), c*N*C*D*fxden/qu, M*C*D*fyden/pw,
            (pw*qu*(1-tail)/(C*D*fxden*fyden)).sqrt()]

def lin(A,h):
    # No row exchanges. Each interval pivot must be strictly positive.
    rows = [a+[v] for a,v in zip(A,h)]
    for i in range(5):
        pivot = rows[i][i]
        assert pivot>0
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(5):
            if i!=j:
                rows[j] = [x-rows[j][i]*b for x,b in zip(rows[j],rows[i])]
    return [r[-1] for r in rows]

def ball(a, b):
    return arb((arb(a)+b)/2,(arb(b)-a)/2)

# Twice the first term in the Cauchy bound at the next possible rate.
assert F(200*10**20*176**4*2**36,32**71)<F(1,10**60)
bounds = []
for kind in ("A","B"):
    exact_g = exact(kind)
    print("offsets",kind,*map(str,exact_g))
    g = list(map(ar,exact_g))
    rt = ar(exact_g[1]/(exact_g[2]*exact_g[4])).sqrt()
    assert 13 < 1000*rt < 15
    box = [ball(arb(7)/8,arb(9)/8)]*5
    for c in (1,-1):
        state = box + [ball(-1,1)]*2
        im = step(state,c,g,rt)
        assert all(7 < 8*v < 9 for v in im)
        jets = [step(state,c,g,rt,i) for i in range(7)]
        M = [[col[j][1] for col in jets] for j in range(5)]
        assert all(sum(abs(t) for t in r[:5]) < arb("0.1") for r in M)
        # Derivative signs need only be tested on a tighter enclosure
        # of the fixed points. Leave both parameter intervals whole.
        for _ in range(4):
            state = step(state,c,g,rt) + state[5:]
        jets = [step(state,c,g,rt,i) for i in range(7)]
        M = [[col[j][1] for col in jets] for j in range(5)]
        A = [[int(i==j)-t for j,t in enumerate(row[:5])] for i,row in enumerate(M)]
        da,db = (lin(A,[r[index] for r in M])[-1] for index in (5,6))
        print(c,"slopes", c*da, -c*db,flush=True)
        assert c*da>0 and c*db<0
        for sign in (-1,1):
            u = sign*c
            I = box
            for _ in range(46):
                I = step(I+[arb(u),arb(-u)],c,g,rt)
            m = rt*I[4]*10**26
            k = m.floor().unique_fmpz()
            assert k is not None and k<m<k+1
            bounds.append(int(k))
            print("edge",k)
assert all(l+1<r for l,r in zip(bounds,bounds[1:]))
print("PASS alternative map, direct linear solves and eight endpoints")
