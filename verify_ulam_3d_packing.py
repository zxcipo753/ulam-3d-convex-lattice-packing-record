"""Exact certificates accompanying the manuscript. Python 3.9+, no dependencies."""
import ast
import itertools
import math
import pathlib
from fractions import Fraction as Q


def need(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def audit():
    source = pathlib.Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(source)
    bad = {"float", "complex", "eval", "exec", "compile", "__import__",
           "pow", "round", "open", "getattr", "setattr", "globals", "locals"}
    count = [0] * 4
    for n in ast.walk(tree):
        if isinstance(n, ast.Assert):
            count[0] += 1
        if isinstance(n, ast.Div):
            count[1] += 1
        if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)):
            count[2] += 1
        if isinstance(n, ast.Call):
            f = n.func
            if ((isinstance(f, ast.Name) and f.id in bad) or
                    (isinstance(f, ast.Attribute) and f.attr in bad)):
                count[3] += 1
        if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name):
            if n.value.id == "math" and n.attr not in {"comb", "isqrt"}:
                count[3] += 1
        if isinstance(n, ast.Import):
            need(all(z.name in {"ast", "itertools", "math", "pathlib"} and
                     z.asname is None for z in n.names), "import")
        if isinstance(n, ast.ImportFrom):
            need(n.module == "fractions" and len(n.names) == 1 and
                 n.names[0].name == "Fraction", "from import")
    need(count == [0] * 4, "AST")
    print("AST " + "/".join(map(str, count)))


def atan_sum(b, n):
    return sum(Q((-1)**j, (2*j+1)*b**(2*j+1)) for j in range(n))


def root(x, d=10**15):
    x = Q(x)
    n = math.isqrt((x.numerator*d*d)//x.denominator)
    need(n*n <= x*d*d < (n+1)**2, "root enclosure")
    return Q(n, d), Q(n+1, d)


PI_LO, PI_HI = Q(31415926535, 10**10), Q(31415926536, 10**10)
S18L, S18U = root(18)
BALL = Q(740481, 10**6)
SQ2L, SQ2U = root(2)
SQ3L, SQ3U = root(3)


def encloses(lo, hi):
    return lo*S18U < PI_LO and hi*S18L > PI_HI and lo > 0


def constants():
    lo = 16*atan_sum(5, 12)-4*atan_sum(239, 5)
    hi = 16*atan_sum(5, 13)-4*atan_sum(239, 4)
    need(PI_LO < lo < hi < PI_HI, "Machin series")
    need(encloses(Q(7404804896, 10**10), Q(7404804898, 10**10)), "ball")
    need(PI_HI < BALL*S18L, "upper target")
    print("7404804896/10^10 < pi/sqrt(18) < 7404804898/10^10")


class Poly:
    """Rational coefficients, constant term first."""
    def __init__(self, data):
        self.c = tuple(Q(x) for x in data)

    def __add__(self, v):
        v = poly(v)
        return Poly(a+b for a,b in itertools.zip_longest(self.c, v.c, fillvalue=0))

    __radd__ = __add__

    def __neg__(self):
        return Poly(-x for x in self.c)

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        v = poly(v)
        c = [Q(0)]*(len(self.c)+len(v.c)-1)
        for i,a in enumerate(self.c):
            for j,b in enumerate(v.c):
                c[i+j] += a*b
        return Poly(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        need(isinstance(n, int) and n >= 0, "polynomial power")
        out = poly(1)
        for _ in range(n):
            out = out*self
        return out

    def __call__(self, x):
        total = 0
        for c in reversed(self.c):
            total = total*x+c
        return total

    def deriv(self):
        return Poly(i*a for i,a in enumerate(self.c) if i)

    def integ(self):
        return Poly([0]+[Q(a, i+1) for i,a in enumerate(self.c)])


def poly(x):
    return x if isinstance(x, Poly) else Poly([x])


Z = Poly([0, 1])


def positive(p, left, right, pieces=1, expected_deg=None, expected_total=None):
    """Bernstein coefficients on equal closed subintervals."""
    n = len(p.c)-1
    if expected_deg is not None:
        need(n == expected_deg, "bernstein degree")
    if expected_total is not None:
        need((n+1)*pieces == expected_total, "bernstein count")
    step = Q(right-left, pieces)
    for k in range(pieces):
        q = p(left+step*(k+Z))
        for j in range(n+1):
            if sum(q.c[i]*Q(math.comb(j,i), math.comb(n,i))
                   for i in range(j+1)) <= 0:
                return False
    return True


T = Q(471, 500)
B = Q(1343, 2500)
RMIN = Q(861, 1000)
RMAX = Q(283, 200)
H0 = Q(93, 100)
C = Q(507, 500)
KAPPA = Q(7, 4)
G = C+Q(3, 10)*(Z-H0)+Q(9, 20)*(Z-H0)**2


def moment(x, t=T, b=B):
    c = Q(1, 3)*(1+b+b*b)
    w = x-t
    a = (Q(2, 3)-t*c-w*b*b*Q(1, 3))*Q(1, 1-c)
    d = t-a
    m = a**3*Q(1, 3)+d*(a*a*c+a*d*(1+2*b+3*b*b)*Q(1, 6)
                        +d*d*(1+3*b+6*b*b)*Q(1, 30))
    m += b*b*w*(t*t*Q(1, 3)+t*w*Q(1, 6)+w*w*Q(1, 30))
    return Q(15, 2)*m


def moment_identity(p):
    # Integrate the three pieces directly in their own affine coordinates.
    # Four nodes identify a cubic. These nodes all have nonnegative plateau.
    c = (1+B+B*B)*Q(1,3)
    for i in range(4):
        w = Q(i,8)
        a = (Q(2,3)-T*c-w*B*B*Q(1,3))*Q(1,1-c)
        need(0 < a < T, "comparison domain")
        pieces = [(0,a,poly(1)), (a,T-a,1-(1-B)*Z), (T,w,B*(1-Z))]
        mass = sum(d*(f**2).integ()(1) for s,d,f in pieces)
        second = sum(d*((s+d*Z)**2*f**2).integ()(1) for s,d,f in pieces)
        need(mass == Q(2,3) and 15*second == 2*p(T+w), "moment integration")


def global_bound():
    need(3*T*T*Q(61289, 100000)**2 < 1 < 3*T*T*Q(61290, 100000)**2, "global bracket")
    need(12*B**4 < 1 and B > Q(1, 2), "torus threshold")
    a = Q(672, 1000)
    need(T*(1+a+a*a) > 2, "linear profile endpoint")
    need(2*(1+a+a*a) > RMIN**2*(1+3*a+6*a*a), "inradius")
    need(2 < RMAX**2, "outer radius")
    p = moment(Z)
    moment_identity(p)
    need(p(T) > C*C and positive(p.deriv(), T, 2*T, 1, 2, 3), "moment floor")
    need(positive(2*p-Z*p.deriv(), T, 2*T, 1, 3, 4), "moment quotient")
    need(T < C*H0 and RMAX*G(RMAX) < 2*T, "support range")
    need(positive(p(Z*G)-G**2, H0, RMAX, 4, 12, 52), "support envelope")

    u = Z
    s = 1+u+u**2+u**3+u**4
    # 2s - 5(1+u) = (u-1)(2u^3+4u^2+6u+3).
    bound = 4*s*(u+2)-KAPPA*u*(u+1)*(2*u**3+4*u**2+6*u+3)
    need(positive(bound, 1, Q(RMAX, RMIN), 8, 5, 48), "angular error ratio")
    # W(z)=w0+w2*z^2. Clear R^3*r*R*(R+r) from the last comparison.
    w0, w2 = 1-KAPPA*Q(1, 2), KAPPA*Q(3, 2)
    f = (G-C).integ()
    g = ((G-C)*Z**2).integ()
    n = C*Z**3+w0*Z**2*(f-f(H0))+w2*(g-g(H0))
    r = RMIN
    gap = n*r*Z*(Z+r)-Z**3*(Z**2+r*Z+r*r-1)
    need(positive(gap, 1, RMAX, 16, 7, 128), "weighted spherical comparison")
    l_tam = Q(89265, 100000)
    d_tam = Q(621, 1000)
    s_tam = 2*l_tam*Q(1, 3*d_tam)
    rhs_tam = 1-s_tam*(1-B)*Q(1, T)
    need(s_tam == Q(5951, 6210) and s_tam > T and rhs_tam > 0 and
         4*l_tam*rhs_tam**2 < 1, "Tammela corollary 0.621")
    for i in range(7):
        y = 1+Q(i,15)
        start = Q(H0,y)
        weighted = ((w0+w2*Z**2)*(G(y*Z)-C)).integ()
        avg = C+weighted(1)-weighted(start)
        need(y**3*avg == n(y), "independent cap integration")
        D = (Z**2*(Z-r)*(y-Z)*(Z+y+r))*Q(1,r*y*(r+y))
        A = Q(y*y+r*y+r*r-1,r*y*(r+y))
        rem = D - (A*Z**3-(Z**5-Z**3)*Q(1,r*y*(r+y))-Z**2)
        need(not any(rem.c), "secant factorization")
        u0 = Q(y,r)
        beta = Q(1+u0, s(u0))
        rem = Z**2-1-beta*(Z**5-1)-(Z-1)*(u0-Z)*(
            beta*(Z**3+(u0+1)*Z**2+(u0**2+u0+1)*Z+
                  u0**3+u0**2+u0+1)-1)
        need(not any(rem.c), "angular error factorization")
    print("Universal bound 500/(471 sqrt(3)) > 61289/100000 and Tammela corollary 0.621 passed.")


def power_floor(x, p, scale=10**10):
    """Largest multiple of 1/scale at most x^p for 0<=x<=1, p>0."""
    x, p = Q(x), Q(p)
    need(0 <= x <= 1 and p > 0, "root domain")
    goal = (x.numerator**p.numerator * scale**p.denominator)//(x.denominator**p.numerator)
    a, b = 0, scale+1
    while a+1 < b:
        mid = (a+b)//2
        if mid**p.denominator <= goal:
            a = mid
        else:
            b = mid
    need(a**p.denominator <= goal < (a+1)**p.denominator, "power bracket")
    return Q(a, scale)


def volume(t, axial=False):
    """Lower bounds on V or I using a 256-term product and a one-sided tail."""
    n = 256
    a, b = t.numerator, t.denominator
    num, den = 1, 1
    for k in range(1, n+1):
        j = k*b
        if axial:
            num *= j*(j+3*a)
            den *= (j+a)*(j+2*a)
        else:
            num *= j*j*(j+3*a)
            den *= (j+a)**3
    lower = Q(num, den)*(1-Q((2 if axial else 3)*t*t, n))
    return Q((lower.numerator*10**10)//lower.denominator, 10**10)


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def det(m):
    return dot(m[0], cross(m[1], m[2]))


def combo(m, v):
    return tuple(dot(col, v) for col in zip(*m))


def cyclic(x, y, z):
    return ((x,y,z), (z,x,y), (y,z,x))


def octa_ok(m):
    d = abs(det(m))
    if d != 38:
        return False
    dual = tuple(cross(m[i-2], m[i-1]) for i in range(3))
    for v in itertools.product(range(-5, 6), repeat=3):
        if 0 < sum(map(abs, v)) < 6 and all(dot(v,w) % d == 0 for w in dual):
            return False
    return True


OCT = cyclic(3, 1, -2)
CYCLE = (4634, 4593, 4552, 4511, 4471, 4430, 4390, 4350,
         4255, 4215, 4176, 4137, 4098, 4059, 4021, 3982)


def cycle_ok(a, b, j):
    p = Q(200, j)
    if not (Q(1, 2) < a < 1 and 0 < b < a and a+b < 1+Q(1, 10)):
        return False
    if a*a+3*b*b < Q(1, 2):
        return False
    single = power_floor(a,p)+2*power_floor(b,p)
    pair = (a+b >= 1 or power_floor(a+b,p)+power_floor(a-b,p) >= 1)
    return single >= 1 and pair and 3**j >= 2**200


def lp():
    m = Q(633, 1000)
    c = Q(379, 500)
    need(volume(Q(2,5)) > m and 4*m**5 < 1, "volume chord")
    need(c**5 > Q(1,4) and m > BALL*c*c*(3-2*c), "large p")
    need((6*m)**15 > 16*PI_HI**15, "near-ball volume chord")
    k = Q(2**32, 9**9)
    for t in (Q(2,5), Q(1,2)):
        r = (1-Q(2,3)*(Q(1,2)-t))*Q(1,3)
        need(((1+r)**8*r)**t.denominator >= k**t.numerator, "AM-GM basis")
    v1, v2 = volume(Q(7,12)), volume(Q(13,20))
    need(v1 > Q(4408,10000) and v2 > Q(3816,10000) and
         volume(Q(73,100)) > Q(3188,10000), "printed volume floors")
    need(v1**4*8 > BALL**4, "D3 interval")
    need(3**7*v1**4 > (4*BALL)**4 and 3**39*v2**20 > (4*BALL)**20,
         "odd BCC endpoint test")
    need(2*min(v1,v2) > BALL, "even BCC endpoint test")
    need(len(CYCLE) == 16, "cycle partition")
    for j,x in enumerate(CYCLE, 130):
        a, b = Q(54 if j < 138 else 55, 100), Q(x, 10000)
        need(cycle_ok(a,b,j), "cyclic lattice " + str(j))
        d = a*(a*a+3*b*b)
        need(det(cyclic(a,b,-b)) == d, "cycle covolume")
        need(volume(Q(j+1,200)) > BALL*d, "cycle density")
    need(octa_ok(OCT), "octahedron inverse")
    need((volume(Q(73,100))*108)**100 > 3**81*(19*BALL)**100 and
         Q(18,19) > BALL, "end interval")
    print("All 3D lp balls. Endpoints, log-concavity chords and 16 cyclic cells passed.")


AXIAL = (
    (685,717,36), (679,718,44), (673,719,51), (667,720,58),
    (661,719,65), (655,719,71), (649,719,77), (643,719,83),
    (637,718,88), (631,717,93), (626,716,98), (620,715,102),
    (614,713,107), (608,712,111), (602,710,115), (596,708,119),
    (590,707,123), (585,705,126), (579,703,130), (573,700,133),
    (567,698,136), (562,696,139), (556,694,142), (550,691,145),
    (545,689,148), (539,687,150), (533,684,153), (528,682,156),
    (522,679,158), (517,676,160), (511,673,162), (506,670,165))


def staggered_ok(a, b, u, p):
    if not (Q(1,2) <= min(a,b) and max(a,b) <= 1 and 0 <= u <= Q(1,2)):
        return False
    for r2,z in ((a*a,Q(1,2)), (b*b,Q(1,2)-u), (a*a+b*b,u)):
        if r2 < 1 and power_floor(r2,p*Q(1,2)) + power_floor(z,p) < 1:
            return False
    return True


def axial():
    i = volume(Q(3,4), True)
    need(i > Q(479,1000), "printed integral floor")
    need(3*SQ2L*i > 2, "square layer, log chord")
    need(len(AXIAL) == 32, "axial partition")
    for j,row in enumerate(AXIAL,96):
        a,b,u = (Q(n,1000) for n in row)
        need(staggered_ok(a,b,u,Q(128,j)), "staggered lattice " + str(j))
        need(4*a*b < 3*SQ2L*volume(Q(j+1,128),True), "staggered density")
    print("Axial p profiles below p=2. Square layers and 32 staggered cells passed.")


AL, BE, GA = Q(29,100), Q(95,100), Q(72,100)


def tilt_slopes(al,be,ga):
    return (2*Q(829,1000)*al > Q(46,100) and
            2*(Q(512,1000)*be+Q(698,1000)*ga) > Q(195,100) and
            2*(Q(948,1000)*ga-Q(318,1000)*(be-al)) > Q(9,10) and
            0 < al < be <= 1 and 0 < ga <= 1 and
            Q(830,1000)*ga+Q(699,1000)*al+Q(1,4)*be+al*ga*Q(1,100)
            < 3*SQ2L*Q(1,4))


def squared():
    lo, mid, hi = Q(81649,100000), Q(8287,10000), Q(829,1000)
    l = Q(122474,100000)
    need(l*l < Q(3,2) and lo*lo < Q(2,3) and
         mid*mid < Q(3,2)*Q(203,300)**2 < hi*hi, "chord domain")
    x, a = Z,Q(1,2)
    denom = 3*(a+x)*(x+1)
    w1 = a*Q(1,3)*denom+(x-a)*(a+2*x)*(x+1)
    w2 = (x-a)*(2*a+x)*(x+1)+(1-x)*(x+2)*(a+x)
    chord = (1+l*x)*Q(1,2)*(Q(3,2)*w1+2*w2)
    need(positive(chord-Q(987,1000)*denom, lo, 1, 1, 4, 5) and
         positive(chord-denom, mid, 1, 1, 4, 5), "two chord regimes")
    q = Q(403,400)
    slack = Q(13,1000)
    need(q*Q(3,8)+6*slack < Q(46,100), "first defect")
    need(q*(Q(3,2)+Q(6,5)*(Q(706,1000)**2-Q(1,4)))+
         3*slack*Q(1000,316) < Q(195,100), "second defect")
    need(2*q*(1-Q(948,1000)**2)*Q(1,1-hi*hi)+
         slack*Q(9,4)*Q(1000,171) < Q(9,10), "third defect")
    al,au = root(Q(11,16))
    dl,du = root(22)
    sl,su = (2*dl-1)*Q(1,12), (2*du-1)*Q(1,12)
    bl,bu = root(Q(3,4)-su*su)[0], root(Q(3,4)-sl*sl)[1]
    need(Q(829,1000) < al < au < Q(830,1000) and
         Q(512,1000) < bl < bu < Q(513,1000) and
         Q(698,1000) < sl < su < Q(6988,10000) and
         su+Q(1,100)*GA < Q(706,1000), "tilt intervals")
    need(tilt_slopes(AL,BE,GA), "tilt adjustment")
    need((1-Q(1,100)*SQ2U*(AL+BE+GA))**2*2 > Q(103,100),
         "noncontacts")
    contacts = set()
    for m,n,k in itertools.product(range(-2,3), repeat=3):
        z = m*m+n*n+k*k+m*(n+k)
        need(2*z >= max(m*m,n*n,k*k), "binary completion")
        if z == 1:
            contacts.add((m,n,k))
    reps = ((1,0,0),(0,1,0),(0,0,1),(-1,1,0),(-1,0,1),(-1,1,1))
    need(contacts == {tuple(s*t for t in v) for v in reps for s in (-1,1)}, "FCC contacts")
    print("Concave squared profiles. Chords, tilt, 12 contacts and outer shell passed.")


def profile_ok(p):
    if len(p) < 2 or p[0] != (0,1) or p[-1][0] != 1:
        return False
    slope = 0
    for (a,x),(b,y) in zip(p,p[1:]):
        if b <= a or y < 0 or y-x > slope*(b-a):
            return False
        slope = Q(y-x,b-a)
    return True


def radius(p,z):
    for (a,x),(b,y) in zip(p,p[1:]):
        if a <= z <= b:
            return x+(z-a)*Q(y-x,b-a)
    return Q(0)


def profile_int(p):
    return sum((b-a)*(x*x+x*y+y*y)*Q(1,3) for (a,x),(b,y) in zip(p,p[1:]))


def primitive_box(m, inside, size=1, expected_bounds=None):
    d = abs(det(m))
    if not d:
        return False
    bounds = []
    ranges = []
    for i in range(3):
        r = size*sum(map(abs, cross(m[i-2],m[i-1])))//d
        if r > 50:
            raise RuntimeError("unexpected box size")
        bounds.append(r)
        ranges.append(range(-r,r+1))
    if expected_bounds is not None:
        need(tuple(bounds) == expected_bounds, "box bounds")
    for v in itertools.product(*ranges):
        if any(v) and inside(*combo(m,v)):
            return False
    return True


def profile_lattice(p,m,expected_bounds=None):
    return profile_ok(p) and primitive_box(m, lambda x,y,z:
        abs(z)<1 and x*x+y*y < radius(p,abs(z))**2, 1, expected_bounds)


def dense(p,m,expected_bounds=None):
    return profile_lattice(p,m,expected_bounds) and 4*abs(det(m)) < 3*SQ2L*profile_int(p)


def scaled(m, q):
    return tuple(tuple(q*x for x in v) for v in m)


CONE = ((0,1),(1,0))
CONE_M = ((0,0,1),(Q(1,2),0,Q(1,2)),(0,Q(2,3),Q(1,3)))
TEST = tuple((Q(a,100),Q(b,100)) for a,b in
             [(0,100),(50,87),(71,71),(82,58),(100,0)])
TEST_M = ((1,0,0),(Q(1,2),Q(792,1000),Q(1,4)),
          (Q(1,2),-Q(543,1000),Q(675,1000)))
ID = ((1,0,0),(0,1,0),(0,0,1))
D3 = ((1,1,0),(1,0,1),(0,1,1))
BCC = ((1,1,1),(2,0,0),(0,2,0))


def rounded(d,r,R,e):
    return d*(1+Q(e,R))**3 > BALL*(1+Q(e,r))**3


def adverse():
    need(dense(CONE,CONE_M,(2,2,1)) and det(CONE_M) == Q(1,3), "bicone")
    need(profile_int(TEST) == Q(953141,1500000) and dense(TEST,TEST_M,(2,1,1)), "tilted rescue")
    need(det(TEST_M) == Q(13407,20000), "test determinant")
    target = 3*SQ2U*profile_int(TEST)*Q(1,4)
    need(target < Q(674,1000) and Q(58,100)**2 > Q(1,3)
         and Q(71,100)**2 > Q(1,2) and Q(82,100)*SQ3L > 2*target
         and Q(87,100)**2-Q(1,4)>target**2, "three axial failures")
    need(rounded(Q(18,19),Q(57,100),1,Q(1,10)) and
         Q(57,100)*SQ3U < 1, "round octahedron")
    need(rounded(PI_LO*Q(1,4),Q(7,10),1,Q(1,25)) and
         Q(7,10)*SQ2U < 1, "round bicone")
    philo, phihi = (Q(1618,1000),Q(1619,1000))
    s = Q(7,8)
    need(philo**2 < 1+philo and phihi**2 > 1+phihi and
         3*s>1+phihi and 2*s>phihi and
         Q(93,100)*SQ3U < philo and 2+phihi < 4, "icosahedron support")
    need(primitive_box(scaled(BCC,s), lambda x,y,z:
         max(abs(x),abs(y),abs(z)) < phihi and abs(x)+abs(y)+abs(z)<1+phihi, phihi, (1,1,1)),
         "icosahedron enclosure")
    need(rounded(Q(20,3)*(1+philo)*Q(1,32*s**3),Q(93,100),2,Q(1,20)),
         "round icosahedron")
    need(primitive_box(scaled(D3,Q(1,2)), lambda x,y,z:
         max(abs(x)+abs(y),abs(y)+abs(z),abs(x)+abs(z)) < 1, 1, (3,3,3)),
         "rhombic dodecahedron")
    need(rounded(1,Q(7,10),1,Q(1,5)), "round rhombic dodecahedron")
    print("Bicone, adversarial profile and four rounded solids passed.")


def controls():
    # Each predicate is a proposed certificate that must fail.
    failed = []
    def reject(name, value):
        if value:
            raise RuntimeError("false certificate accepted: " + name)
        need(name not in failed, "duplicate control")
        failed.append(name)

    reject("overstated ball lower bound", encloses(BALL,Q(3,4)))
    reject("understated ball upper bound", encloses(Q(7,10),Q(74048,100000)))
    reject("false pi interval", 16*atan_sum(5,13)-4*atan_sum(239,4) > Q(22,7))
    reject("low s18 endpoint", S18L**2 > 18)
    reject("cone fixed axial FCC meets target", 6*(SQ3L-1) <= S18U)
    reject("decreasing slope violation", profile_ok(((0,1),(Q(1,2),Q(2,5)),(1,0))))
    reject("nonmonotone", profile_ok(((0,1),(Q(1,2),Q(11,10)),(1,0))))
    reject("repeated height", profile_ok(((0,1),(0,1),(1,0))))
    reject("wrong normalization", profile_ok(((0,Q(9,10)),(1,0))))
    reject("bicone compressed", profile_lattice(CONE,scaled(CONE_M,Q(999,1000))))
    reject("bicone wrong shift", profile_lattice(CONE, (CONE_M[0],CONE_M[1],
                                                         (0,Q(2,3),Q(1,4)))))
    reject("tilt contact", profile_lattice(TEST,(TEST_M[0],TEST_M[1],
                                                (Q(1,2),-Q(53,100),Q(675,1000)))))
    reject("hidden layer two", profile_lattice(CONE, ((1,0,0),(0,1,0),
                                                       (Q(1,2),Q(1,2),Q(9,20)))))
    reject("hidden layer three", profile_lattice(CONE, ((Q(9,4),0,0),(0,1,0),
                                                         (Q(3,4),0,Q(3,10)))))
    reject("singular basis", profile_lattice(CONE,(ID[0],ID[1],ID[0])))
    reject("D3 axial vector", primitive_box(scaled(D3,Q(49,100)),
                                           lambda x,y,z: abs(x)+abs(y)+abs(z)<1))
    reject("wrong octahedral residue lattice", octa_ok(((1,0,0),(0,2,0),(0,0,19))))
    reject("BCC compressed", primitive_box(scaled(BCC,Q(1,2)),
                                          lambda x,y,z: x*x+y*y+z*z<1))
    reject("cyclic single", cycle_ok(Q(54,100),Q(44,100),130))
    reject("cyclic pair", cycle_ok(Q(1,2)+Q(1,1000),Q(45,100),145))
    reject("staggered diagonal", staggered_ok(Q(1,2),Q(1,2),0,1))
    reject("staggered axial", staggered_ok(Q(3,5),Q(4,5),Q(1,8),Q(4,3)))
    reject("lost first tilt contact", tilt_slopes(Q(27,100),BE,GA))
    reject("lost second tilt contact", tilt_slopes(AL,Q(4,5),Q(73,100)))
    reject("lost sum contact", tilt_slopes(AL,Q(1),Q(67,100)))
    reject("excess tilt determinant", tilt_slopes(AL,Q(98,100),Q(75,100)))
    reject("torus threshold above allowance", 12*Q(54,100)**4 < 1)
    reject("excess moment floor", moment(T) > Q(102,100)**2)
    reject("inflated envelope", positive(moment(Z*G)-(G+Q(1,100))**2,H0,RMAX,4))
    reject("negative polynomial between endpoints", positive((Z-Q(1,2))**2-Q(1,16),0,1,4))
    reject("unsupported rounding", rounded(PI_LO*Q(1,4),Q(7,10),1,1))
    need(len(failed) >= 15, "negative controls")
    print("Rejected",len(failed),"distinct negative controls.")


def main():
    audit()
    constants()
    global_bound()
    squared()
    lp()
    axial()
    adverse()
    controls()
    print("PASS")


if __name__ == "__main__":
    main()
