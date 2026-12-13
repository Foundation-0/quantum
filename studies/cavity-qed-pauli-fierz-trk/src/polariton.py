"""A harmonic dipole in one mode. All roots denote the non-negative real branch."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import lcm


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def parameters(m, c, lam):
    require(all(type(x) in (Q, int) for x in (m, c, lam)), "rational inputs required")
    m, c, lam = map(Q, (m, c, lam))
    require(m > 0 and c > 0, "non-positive frequency")
    return m, c, lam


@dataclass(frozen=True)
class Root:
    """u + v sqrt(r) with rational coefficients. Keep each operation in one field."""

    u: Q
    v: Q
    r: Q

    def __post_init__(self):
        require(self.r >= 0, "non-real radical")
        for key in ("u", "v", "r"):
            value = getattr(self, key)
            require(type(value) in (int, Q), "inexact input")
            object.__setattr__(self, key, Q(value))

    def lift(self, x):
        if isinstance(x, Root):
            require(self.r == x.r, "mixed radicands")
            return x
        return Root(x, 0, self.r)

    def __add__(self, x):
        x = self.lift(x)
        return Root(self.u + x.u, self.v + x.v, self.r)

    __radd__ = __add__

    def __neg__(self):
        return Root(-self.u, -self.v, self.r)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        x = self.lift(x)
        return Root(self.u*x.u + self.r*self.v*x.v, self.u*x.v + self.v*x.u, self.r)

    __rmul__ = __mul__

    def sign(self):
        # Only square after separating opposite signs. Works for square r as well.
        u, v = self.u, self.v
        if not v or not self.r:
            return (u > 0) - (u < 0)
        if v < 0:
            return -(-self).sign()
        if u >= 0:
            return 1
        difference = self.r*v*v - u*u
        return (difference > 0) - (difference < 0)

    def triple(self):
        return [str(x) for x in (self.u, self.v, self.r)]


def mm(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col, strict=True))
                       for col in zip(*b, strict=True)) for row in a)


def transpose(a):
    return tuple(zip(*a, strict=True))


def blocks(a, b):
    return tuple(row + (0, 0) for row in a) + tuple((0, 0) + row for row in b)


def minors(matrix):
    """Leading minors by integer Bareiss elimination, with no row interchanges."""
    n = len(matrix)
    require(n > 0 and all(len(row) == n for row in matrix), "square matrix required")
    scale = lcm(*(x.denominator for row in matrix for x in row))
    a = [[int(scale*x) for x in row] for row in matrix]
    previous = 1
    result = []
    for k in range(n):
        pivot = a[k][k]
        result.append(Q(pivot, scale**(k+1)))
        if k+1 < n:
            require(pivot != 0, "zero intermediate leading minor")
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j], remainder = divmod(a[i][j]*pivot - a[i][k]*a[k][j], previous)
                require(not remainder, "non-exact Bareiss division")
        previous = pivot
    return tuple(result)


def gauges(m, c, lam):
    """Canonical pairs (X,Y,px,py), X = dipole, Y = q/sqrt(c)."""
    m, c, lam = parameters(m, c, lam)
    k = ((m+lam**2, lam*c), (lam*c, c*c))
    t = ((m, 0), (0, 1))
    a = lam/c
    length = blocks(k, t)
    velocity = blocks(((m, 0), (0, c*c)), ((m, m*a), (m*a, 1+m*a*a)))
    shear = blocks(((1, 0), (-a, 1)), ((1, a), (0, 1)))
    j = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
    require(mm(transpose(shear), mm(j, shear)) == j, "non-canonical shear")
    require(mm(transpose(shear), mm(length, shear)) == velocity, "gauge mismatch")
    # U leaves X invariant, so removing the DSE subtracts the same X² in both.
    def omit(h):
        return ((h[0][0]-lam**2,) + h[0][1:],) + h[1:]
    require(mm(transpose(shear), mm(omit(length), shear)) == omit(velocity),
            "transformed omission")
    return length, velocity


@dataclass(frozen=True)
class Certificate:
    h: tuple
    leading: tuple
    discriminant: Q
    modes2: tuple
    vp: Root
    vq: Root
    shift: Root
    derivative: Root


def certify(m, c, lam):
    m, c, lam = parameters(m, c, lam)
    length, velocity = gauges(m, c, lam)
    leading = minors(length)
    other = minors(velocity)
    require(min(other) > 0 and other[-1] == leading[-1], "velocity minors")

    # R = sqrt(TK) = (TK + mc I)/S. Keep the rational numerator throughout.
    k = tuple(row[:2] for row in length[:2])
    t = ((m, 0), (0, 1))
    a = mm(t, k)
    tr = a[0][0] + a[1][1]
    disc = tr*tr - 4*leading[-1]
    modes = tuple(Root(tr/2, Q(s, 2), disc) for s in (-1, 1))
    s2 = tr + 2*m*c
    r = ((a[0][0]+m*c, a[0][1]), (a[1][0], a[1][1]+m*c))
    require(mm(r, r) == tuple(tuple(x*s2 for x in row) for row in a), "matrix root")
    adj = ((r[1][1], -r[0][1]), (-r[1][0], r[0][0]))
    inv_s = Root(0, 1/s2, s2)
    # Position covariance R^{-1}T/2 and momentum covariance T^{-1}R/2.
    xx = mm(adj, t)
    pp = mm(((1/m, 0), (0, 1)), r)
    require(mm(xx, pp) == ((m*c*s2, 0), (0, m*c*s2)), "covariance inverse")
    cov_xy = inv_s * (xx[0][1]/(2*m*c))
    cov_yy = inv_s * (xx[1][1]/(2*m*c))
    vp = inv_s * (pp[1][1]/(2*c))
    vq = c*cov_yy
    # Hellmann–Feynman via <dH/dc> in fixed canonical variables, vacuum subtracted.
    slope = lam*cov_xy + c*cov_yy - Q(1, 2)
    return Certificate(length, leading, disc, modes, vp, vq, Root(-(m+c)/2, Q(1, 2), s2),
                       slope)


def pole_sums(m, c, cert):
    """The q-TRK weights are the photon entries of the spectral projectors."""
    lo, hi = cert.modes2
    gap2 = cert.discriminant
    low_weight = (hi-c*c)*Root(0, Q(1, gap2), gap2) if gap2 else Root(1, 0, 0)
    high_weight = 1-low_weight
    require(min(low_weight.sign(), high_weight.sign()) >= 0, "negative spectral weight")
    require((low_weight*lo+high_weight*hi-c*c).sign() == 0, "p sum rule")
    # Square the first frequency moment using Ω₋Ω₊ = mc.
    first2 = (low_weight*low_weight*lo + high_weight*high_weight*hi +
              2*m*c*low_weight*high_weight)
    p2 = cert.vp*cert.vp
    require(p2.v == 0 and (first2-4*c*c*p2.u).sign() == 0, "two-pole momentum")
    require((first2-c*c).sign() <= 0, "moment Cauchy–Schwarz")


def validate(m, c, lam, cert):
    """Independent scalar identities for the supplied parameters and certificate."""
    m, c, lam = parameters(m, c, lam)
    require(all(type(x) in (int, Q) for row in cert.h for x in row) and
            all(type(x) in (int, Q) for x in (*cert.leading, cert.discriminant)),
            "inexact certificate")
    d, w, det = m*lam**2, m+c, (m*c)**2
    tr, s2 = m*m+c*c+d, w*w+d
    require(cert.h == blocks(((m+lam**2, lam*c), (lam*c, c*c)), ((m, 0), (0, 1))),
            "coupling or self-energy")
    require(cert.leading == (m+lam**2, m*c*c, det, det) and min(cert.leading) > 0,
            "Sylvester certificate")
    require(cert.discriminant == (m*m+d-c*c)**2 + 4*d*c*c, "spectral discriminant")
    lo, hi = cert.modes2
    require(lo.sign() > 0 and (hi-lo).sign() >= 0 and
            (lo+hi-tr).sign() == (lo*hi-det).sign() == 0, "squared normal frequencies")
    pole_sums(m, c, cert)
    p, q = cert.vp, cert.vq
    require(p.sign() > 0 and (2*p-1).sign() <= 0 and (2*q-1).sign() >= 0,
            "quadrature bound")
    require((4*s2*p*p-w*w).sign() == 0, "momentum variance")
    require((4*p*q-1-Q(c*d, m*s2)).sign() == 0, "uncertainty product")
    require(cert.shift.sign() >= 0 and ((2*cert.shift+w)*(2*cert.shift+w)-s2).sign() == 0,
            "ground shift")
    slope = cert.derivative
    require(slope.sign() <= 0 and (slope-p+Q(1, 2)).sign() == 0 and
            ((2*slope+1)*(2*cert.shift+w)-w).sign() == 0, "frequency derivative")


def compare(m, c, lam):
    """Matched controls. The off-diagonal changes only, except in the omitted case."""
    m, c, lam = parameters(m, c, lam)
    a, b, e = m+lam**2, lam*c, c*c

    def determinant(x, y):
        return m*minors(((x, y), (y, e)))[1]

    full, omitted = determinant(a, b), determinant(m, b)
    flipped, perturbed = determinant(a, -b), determinant(a, Q(5, 4)*b)
    require(full == flipped == (m*c)**2, "coupling sign")
    require(omitted == full-m*b*b and perturbed == full-Q(9, 16)*m*b*b, "controls")
    # Permute the two potential diagonals while keeping T fixed.
    scrambled_trace = m*e+a
    require(m*minors(((e, b), (b, a)))[1] == full, "scrambled determinant")
    require((scrambled_trace == m*a+e) == ((m-1)*(e-a) == 0), "scrambled trace")
    # Alternate label l with effective physical coupling l sqrt(m/c).
    # Congruence by diag(1,1/sqrt(c)) divides the physical determinant by c.
    alt = c*minors(((m*m+lam**2*m*m/c, lam*m), (lam*m, c)))[1]
    alt_omitted = c*minors(((m*m, lam*m), (lam*m, c)))[1]
    require(alt == full and alt_omitted == m*m*c*(c-lam**2), "alternate coupling")
    return dict(pf=full, omitted=omitted, sign_reversed=flipped, perturbed=perturbed,
                scrambled_trace_change=scrambled_trace-(m*a+e), alternate_omitted=alt_omitted)
