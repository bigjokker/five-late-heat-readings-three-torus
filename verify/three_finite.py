"""Two late intervals on a fixed three-torus.
Integer enclosure, using Python's standard library only. Run with assertions enabled.
See THREE_FINITE.md for the equations, uniform Gaussian tail and domain reduction.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product

if not __debug__:
    raise RuntimeError("assertions must be enabled")

# All bounds in a Box are integers divided by S. No floating point.
S = 10**75
N = 7

class Box:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi):
        assert type(lo) == type(hi) == int and lo <= hi
        self.lo, self.hi = lo, hi
    def __repr__(self):
        return "[" + str(self.lo) + ", " + str(self.hi) + "]/S"
    def bounds(self, n):
        p = S//10**n
        return self.lo//p, -(-self.hi//p)
    def __neg__(b):
        return Box(-b.hi, -b.lo)
    def __add__(a, b):
        if not isinstance(b, Box):
            if isinstance(b, Jet):
                return NotImplemented
            b = box(b)
        return Box(a.lo+b.lo, a.hi+b.hi)
    __radd__ = __add__
    def __sub__(a, b):
        return a+(-b)
    def __rsub__(a, b):
        return (-a)+b
    def __mul__(a, b):
        if not isinstance(b, Box):
            if isinstance(b, Jet):
                return NotImplemented
            b = box(b)
        p = [a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi]
        return Box(min(p)//S, -(-max(p)//S))
    __rmul__ = __mul__
    def reciprocal(a):
        if a.hi < 0:
            return -((-a).reciprocal())
        assert a.lo > 0
        return Box(S*S//a.hi, -(-S*S//a.lo))
    def sqrt(a):
        assert a.lo > 0
        return Box(isqrt(a.lo*S), 1+isqrt(a.hi*S))
    def mag(a):
        return max(-a.lo, a.hi)

def box(x, y=None):
    if isinstance(x, Box):
        assert y is None
        return x
    assert isinstance(x, (int, F))
    if y is None:
        y = x
    assert isinstance(y, (int, F)) and x <= y
    return Box(x*S//1, -(-y*S//1))

ZERO = box(0)
ONE = box(1)
def jet(x):
    if isinstance(x, Jet):
        return x
    return Jet(box(x), [ZERO]*N)

class Jet:
    __slots__ = ("v", "d")
    def __init__(self, val, der):
        self.v, self.d = val, der
        assert len(der) == N
    def __neg__(a):
        return Jet(-a.v, [-t for t in a.d])
    def __add__(a,b):
        b = jet(b)
        return Jet(a.v+b.v, [i+j for i,j in zip(a.d,b.d)])
    __radd__ = __add__
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return (-a)+b
    def __mul__(a,b):
        b = jet(b)
        return Jet(a.v*b.v, [i*b.v+a.v*j for i,j in zip(a.d,b.d)])
    __rmul__ = __mul__
    def reciprocal(a):
        t = a.v.reciprocal()
        return Jet(t, [-(t*t)*i for i in a.d])
    def __truediv__(a,b):
        return a*jet(b).reciprocal()
    def __rtruediv__(a,b):
        return jet(b)*a.reciprocal()
    def sqrt(a):
        t = a.v.sqrt()
        return Jet(t, [(2*t).reciprocal()*i for i in a.d])

def var(i,x):
    return Jet(x, [ONE if j==i else ZERO for j in range(N)])

def inv(A):
    n = len(A)
    aug = [[F(x) for x in row]+[F(int(i==j)) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        k = next(j for j in range(i,n) if aug[j][i])
        aug[i], aug[k] = aug[k], aug[i]
        aug[i] = [x/aug[i][i] for x in aug[i]]
        for j in range(n):
            if i != j:
                aug[j] = [x-aug[j][i]*y for x,y in zip(aug[j],aug[i])]
    return [row[n:] for row in aug]

def rate(v):
    i,j,k = v
    return 101*i*i+99*j*j+98*k*k-98*i*j+2*i*k-97*j*k

def coeff(distinct):
    labels = [(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,1,0),(1,1,1)]
    assert [rate(v) for v in labels] == [98,99,100,101,102,105]
    assert {v for v in product(range(-2,3), repeat=3) if 0 < rate(v) < 176} == (
         set(labels) | {tuple(-a for a in v) for v in labels})
    # 25||v||^2 <= Q[v]. Shift all data by the first rate 98.
    h = F(1,1024)
    def col(v):
        m = rate(v)-98
        if distinct:
            return (1,F(31,32)**m,F(15,16)**m,h**m,(h*F(31,32))**m)
        return (1,m,m*m,h**m,m*h**m)
    A = inv(list(zip(*(col(v) for v in labels[:-1]))))
    g = [-sum(a*b for a,b in zip(row, col(labels[-1]))) for row in A]
    assert all(g[i]*(-1)**(5-i)>0 for i in range(5))
    assert all(sum(map(abs,row)) < 10**20*abs(t) for row,t in zip(A,g))
    assert max(abs(t)/32**(105-rate(v)) for v,t in zip(labels,g)) < F(1,2000)
    w,v,Y,u,X = g
    assert abs(u/X) < F(8,5) and abs(w/Y)/32**2 < F(1,10**6)
    r = box(v/(X*Y)).sqrt()
    assert 13*S < 1000*r.lo <= 1000*r.hi < 15*S
    # Tail bound including Cauchy on discs of radius 1/100. 2^(1/5) < 2.
    assert 100*10**20*2*176**4 * 2**36 * 10**60 < 2**(5*71)
    print("x0 = exp(-T0) times 10^30", r.bounds(30))
    return g,r

ERR = Box(-S//10**60, S//10**60)
TAIL = Jet(ERR, [ERR]*N)

def update(c, domain, aa, bb):
    # State f_u, f_w, f_X, f_Y, y. Last two independent parameters a,b.
    fu,fw,fx,fy,y,a,b = [var(i,x) for i,x in enumerate(domain+[aa,bb])]
    x = ROOT*y
    w,_,Y,u,X = G
    x2 = x*x
    x3 = x2*x
    x4 = x2*x2
    k = box(u/X)*x
    j = box(w/Y)*x2
    U = c*box(u)*x4*fu
    W = c*box(w)*x4*x3*fw
    R = c*box(X)*x3*fx
    P = box(Y)*x4*x*fy
    ap = 1-a*a
    bq = 1-b*b
    pv = (1-ap*P*P).sqrt()
    pw = (1-ap*W*W).sqrt()
    qu = (1-bq*U*U).sqrt()
    qv = c*(1-bq*R*R).sqrt()
    # P_X, R_Y, B_Z.
    px = pv+a*P
    ry = qv+b*R
    pz = px*pw+(a*pv-ap*P)*W
    rz = ry*qu+(b*qv-bq*R)*U
    Z = pz*rz
    # Each occurrence of L includes an independent enclosure of Z-E_i.
    L = Z-TAIL
    z = px/ry
    m = 1+(TAIL-TAIL)/L
    C = m*(1+TAIL/L)
    return [
        c*L,
        c*L,
        (c*L/px - k*fu*qv)/qu,
        (L/ry-j*c*fw*pv)/pw,
        (C/((1-k*z*m)*(1-j*m/z))).sqrt()
    ]

RANGE = box(-1,1)
D = box(F(7,8),F(9,8))
def certify(c):
    image = update(c,[D]*5,RANGE,RANGE)
    assert all(D.lo < a.v.lo and a.v.hi < D.hi for a in image)
    norm = max(sum(x.mag() for x in a.d[:5]) for a in image)
    assert norm*2 < S
    print("c",c,"contraction norm upper /10000",1+(10000*norm)//S)
    # Solve both derivative systems by interval iteration.
    for index in (5,6):
        h = 2*max(a.d[index].mag() for a in image)
        deriv = [Box(-h,h)]*5
        for _ in range(12):
            deriv = [a.d[index]+sum((q*z for q,z in zip(a.d[:5],deriv)),ZERO)
                     for a in image]
        orientation = c if index == 5 else -c
        print("dy/d"+("a" if index==5 else "b"),"times 10^14",deriv[4].bounds(14))
        assert (orientation*deriv[4]).lo > 0
    result = []
    for sign in (-1,1):
        # Extremize x=exp(-T), in increasing x order.
        a,b = box(sign*c),box(-sign*c)
        state = [D]*5
        for _ in range(40):
            state = [z.v for z in update(c,state,a,b)]
        x = ROOT*state[-1]
        lo,hi = x.bounds(26)
        assert hi-lo == 1
        result.append(x)
        print("x endpoint times 10^26",lo,hi)
    assert result[0].hi < result[1].lo
    if c > 0:
        assert result[1].hi < ROOT.lo
    else:
        assert ROOT.hi < result[0].lo

for distinct in (False,True):
    print("five ordinary times" if distinct else "triple and double")
    G,ROOT = coeff(distinct)
    certify(1)
    certify(-1)
print("PASS")
