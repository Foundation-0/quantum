"""Exact finite operators in a diagonal Gram metric. Matter index comes first."""

from fractions import Fraction as Q
from math import factorial


def require(ok, name):
    if not ok:
        raise ValueError(name)


def rational(x):
    if type(x) not in (int, Q):
        raise TypeError("expected an integer or Fraction")
    return Q(x)


def diagonal(entries):
    return [[Q(a) if i == j else Q(0) for j in range(len(entries))]
            for i, a in enumerate(entries)]


def identity(n):
    return diagonal([1] * n)


def scale(a, x):
    return [[a * u for u in row] for row in x]


def add(*terms):
    return [[sum(values) for values in zip(*rows, strict=True)]
            for rows in zip(*terms, strict=True)]


def subtract(x, y):
    return add(x, scale(-1, y))


def multiply(x, y):
    columns = list(zip(*y, strict=True))
    return [[sum((a * b for a, b in zip(row, col, strict=True) if a and b), Q(0))
             for col in columns] for row in x]


def square(x):
    return multiply(x, x)


def tensor(x, y):
    return [[a * b for a in r for b in s] for r in x for s in y]


def comm(x, y):
    return subtract(multiply(x, y), multiply(y, x))


def trk(x, h):
    return comm(x, comm(h, x))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def fock(n, w):
    """f_j = (a†/√(2w))^j |0>. X=q/√w and D=i√w p are rational."""
    w = rational(w)
    require(type(n) is int and n > 0 and w > 0, "invalid oscillator")
    up, down = diagonal([0] * n), diagonal([0] * n)
    for j in range(1, n):
        up[j][j - 1] = Q(1)
        down[j - 1][j] = Q(j)
    x = add(up, scale(1 / (2 * w), down))
    d = subtract(scale(Q(1, 2), down), scale(w, up))
    energy = diagonal([w * (j + Q(1, 2)) for j in range(n)])
    edge = diagonal([0] * (n - 1) + [n])
    weights = [factorial(j) / (2 * w) ** j for j in range(n)]
    return energy, x, d, edge, weights


def matter(kind, m, levels):
    if kind == "harmonic":
        # μ=√m x_m. The dimensionless matter ladder has unit frequency.
        h, mu, d, edge, weights = fock(levels, Q(1))
        return scale(m, h), mu, d, edge, weights
    if kind == "qubit":
        mu = [[0, 1], [1, 0]]
    elif kind == "ladder":
        mu = [[0, 3, 0], [3, 0, 4], [0, 4, 0]]
    elif kind == "lambda":
        mu = [[0, 0, 3], [0, 0, 4], [3, 4, 0]]
    else:
        raise ValueError("unknown matter system")
    mu = scale(Q(1, 1 if kind == "qubit" else 5), mu)
    return diagonal([j * m for j in range(len(mu))]), mu, None, None, [Q(1)] * len(mu)


def exp_nilpotent(a):
    """Finite exponential for a strictly triangular matrix."""
    term = result = identity(len(a))
    for j in range(1, len(a)):
        term = scale(Q(1, j), multiply(a, term))
        result = add(result, term)
    return result


class Cavity:
    """m is the level spacing, c the photon frequency and lam the coupling."""

    def __init__(self, kind, n, m, c, lam, levels=3):
        m, c, lam = map(rational, (m, c, lam))
        self.m, self.c, self.lam = m, c, lam
        require(m > 0 and c > 0, "non-positive frequency")
        h, mu, dm, em, wm = matter(kind, m, levels)
        hp, x, d, ep, wp = fock(n, c)
        self.n, self.h, self.mu, self.dm, self.em = n, h, mu, dm, em
        self.hp, self.x, self.d, self.ep = hp, x, d, ep
        self.weights = [a * b for a in wm for b in wp]
        self.im, self.ip = identity(len(h)), identity(n)
        self.free = add(tensor(h, self.ip), tensor(self.im, hp))

    def self_energy(self, project_square=True):
        # Projecting μ² differs from squaring its compression for an oscillator.
        mu2 = square(self.mu)
        if self.em is not None and project_square:
            mu2 = add(mu2, scale(Q(1, 2), self.em))
        return scale(self.lam ** 2 / 2, tensor(mu2, self.ip))

    def length(self, dse=True, project_square=True):
        h = add(self.free, scale(self.c * self.lam, tensor(self.mu, self.x)))
        return add(h, self.self_energy(project_square)) if dse else h

    def velocity_minimal(self, strength, dse=True, a2=True):
        """Project the velocity interaction with a supplied diamagnetic strength.

        The finite transition table fixes the current through [H_m,μ].
        It cannot fix the full matter sum rule, so strength is explicit.
        """
        strength = rational(strength)
        require(strength > 0, "non-positive diamagnetic strength")
        r = self.lam / self.c
        h = add(self.free, scale(r, tensor(comm(self.h, self.mu), self.d)))
        if a2:
            minus_d2 = subtract(scale(self.c / 2, self.ep), square(self.d))
            h = add(h, scale(strength * r ** 2 / 2, tensor(self.im, minus_d2)))
        return h if dse else subtract(h, self.self_energy())

    def velocity_harmonic(self, dse=True, a2=True):
        """Project after D_m ↦ D_m + λD/c. Dropping A² is a separate change."""
        require(self.dm is not None, "expected harmonic matter")
        return self.velocity_minimal(self.m, dse, a2)

    def velocity_polynomial(self, dse=True):
        """Return exponent → rational matrix for t=exp(−λ²/(4c)).

        For μ³=μ, the spectral projections P_i give the translated matter
        blocks P_i H_m P_j exp(−(i−j)λD/c). Normal ordering before projection
        leaves two finite triangular exponentials and t^((i−j)²).
        """
        require(self.dm is None, "use velocity_harmonic for oscillator matter")
        u2 = square(self.mu)
        require(multiply(u2, self.mu) == self.mu, "dipole spectrum")
        projections = {-1: scale(Q(1, 2), subtract(u2, self.mu)),
                       0: subtract(self.im, u2),
                       1: scale(Q(1, 2), add(u2, self.mu))}
        result = {0: tensor(self.im, self.hp)}
        up = scale(Q(1, 2), subtract(self.x, scale(1 / self.c, self.d)))
        down = add(scale(self.c, self.x), self.d)
        for i, pi in projections.items():
            for j, pj in projections.items():
                power = (i - j) ** 2
                a = (i - j) * self.lam / self.c
                normal = multiply(exp_nilpotent(scale(a * self.c, up)),
                                  exp_nilpotent(scale(-a / 2, down)))
                block = tensor(multiply(multiply(pi, self.h), pj), normal)
                result[power] = add(result[power], block) if power in result else block
        if not dse:
            result[0] = subtract(result[0], self.self_energy())
        return result

    def defects(self, h):
        """Return the full q and p defects, and the matter double commutator."""
        free_trk = scale(self.c, identity(len(h)))
        q = scale(self.c, trk(tensor(self.im, self.x), h))
        p = scale(-1 / self.c, trk(tensor(self.im, self.d), h))
        return subtract(q, free_trk), subtract(p, free_trk), trk(tensor(self.mu, self.ip), h)


def weighted(h, weights):
    return [[w * a for a in row] for row, w in zip(h, weights, strict=True)]


def check_symmetric(h):
    require(all(h[j][i] == row[j] for i, row in enumerate(h)
                for j in range(i)), "Gram adjoint")


def positive_rank(h, weights):
    """Certify semidefiniteness by exact Schur complements, allowing null pivots."""
    a = weighted(h, weights)
    check_symmetric(a)
    rank = 0
    while a:
        p, v = a[0][0], a[0][1:]
        require(p > 0 or (p == 0 and not any(v)), "negative direction")
        a = [row[1:] for row in a[1:]]
        if p > 0:
            rank += 1
            a = [[x - u * w / p for x, w in zip(row, v, strict=True)]
                 for row, u in zip(a, v, strict=True)]
    return rank


def check_length(s):
    im, ip, c, lam = s.im, s.ip, s.c, s.lam
    boundary = tensor(im, s.ep)
    require(comm(s.d, s.x) == subtract(ip, s.ep), "canonical boundary")
    shifted = add(scale(c, tensor(im, s.x)), scale(lam, tensor(s.mu, ip)))
    twice = add(square(shifted), scale(-1, tensor(im, square(s.d))), scale(c, boundary))
    bare = tensor(s.h, ip)
    with_square = s.length(project_square=False)
    require(twice == scale(2, subtract(with_square, bare)), "completed square")
    positive_rank(subtract(s.length(), bare), s.weights)

    q = scale(-c, boundary)
    p = subtract(q, scale(lam, tensor(s.mu, comm(s.d, s.ep))))
    matter_sum = tensor(trk(s.mu, s.h), ip)
    if s.em is not None:
        require(matter_sum == scale(s.m, tensor(subtract(im, s.em), ip)), "matter edge")
    for h in (s.length(False), with_square):
        require(s.defects(h) == (q, p, matter_sum), "length sum rules")
    if s.em is not None:
        extra = scale(lam ** 2 / 4, tensor(trk(s.mu, s.em), ip))
        require(s.defects(s.length()) == (q, p, add(matter_sum, extra)), "projected μ²")


def check_velocity(s):
    strength = s.m if s.dm is not None else 4*s.m
    h = s.velocity_minimal(strength)
    check_symmetric(weighted(h, s.weights))
    require(subtract(h, s.velocity_minimal(strength, False)) == s.self_energy(), "image of DSE")
    require(trace(subtract(h, s.velocity_minimal(strength, a2=False))) ==
            len(s.h) * strength * s.lam ** 2 * s.n ** 2 / (4 * s.c), "A² trace")
    if s.dm is not None:
        require(comm(s.h, s.mu) == scale(-s.m, s.dm), "harmonic current")
        positive_rank(subtract(h, tensor(s.im, s.hp)), s.weights)
        return

    v = s.velocity_polynomial()
    dropped = s.velocity_polynomial(False)
    dropped[0] = add(dropped[0], s.self_energy())
    require(dropped == v, "velocity omission")
    v[0] = subtract(v[0], tensor(s.im, s.hp))

    # The vacuum fixes the initial values. The annihilation recurrence
    # determines all higher rows, with the first row fixed by adjointness.
    mu = tensor(s.mu, s.ip)
    down = tensor(s.im, add(scale(s.c, s.x), s.d))
    vacuum = add(*([row[::s.n] for row in block[::s.n]] for block in v.values()))
    require(vacuum == s.h, "velocity vacuum")
    for k, block in v.items():
        check_symmetric(weighted(block, s.weights))
        gap = comm(mu, block)
        require(comm(mu, gap) == scale(k, block), "dipole gap")
        residual = subtract(comm(down, block), scale(s.lam, gap))
        require(all(not any(row) for i, row in enumerate(residual)
                    if (i + 1) % s.n), "velocity recurrence")


def cutoff_ground():
    s = Cavity("qubit", 3, Q(3, 2), 1, 3)
    v = [1, 0, 1, 0, Q(-4, 3), 0]
    vector = [[Q(x)] for x in v]
    for dse, energy in ((True, 3), (False, Q(-3, 2))):
        residual = subtract(s.length(dse), scale(energy, identity(6)))
        require(multiply(residual, vector) == [[0]] * 6, "eigenvector")
        require(positive_rank(residual, s.weights) == 5, "simple ground state")

    def mean(a):
        bra = [[x * w for x, w in zip(v, s.weights, strict=True)]]
        return multiply(multiply(bra, a), vector)[0][0] / multiply(bra, vector)[0][0]

    d = tensor(s.im, s.d)
    require(mean(d) == 0, "mean momentum")
    variance = -mean(square(d)) / s.c
    projected = variance + mean(tensor(s.im, s.ep)) / 2
    require((variance, projected) == (Q(24, 43), Q(75, 86)), "cutoff squeezing")
    return {"energy": "3", "without_dse": "-3/2", "var_p": str(variance),
            "projected_p2": str(projected)}


def drift(lam):
    """μ=+1 spin and a truncated displaced vacuum, c=1 and m=3/2."""
    n = 1 + lam ** 2
    h, x, _, _, weights = fock(n, Q(1))
    v = [Q((-lam) ** j, factorial(j)) for j in range(n)]
    norm = [w * a * a for w, a in zip(weights, v, strict=True)]
    bra = [[w * a for w, a in zip(weights, v, strict=True)]]
    photon = add(h, scale(lam, x))
    energy = Q(3, 4) + multiply(multiply(bra, photon), [[a] for a in v])[0][0] / sum(norm)
    top = norm[-1] / sum(norm)
    require(energy == Q(5, 4) - Q(lam ** 2, 2) * (1 - top), "displacement")
    require(norm[-2] == 2 * norm[-1] and energy <= Q(5, 4) - Q(lam ** 2, 3), "drift")
    return str(energy)


def verify():
    cases = 0
    for kind in ("qubit", "lambda", "ladder", "harmonic"):
        for n, c, lam in ((1, 1, 0), (2, Q(2, 3), Q(-5, 4)), (3, 1, 3), (5, 2, 1)):
            s = Cavity(kind, n, Q(3, 2), c, lam)
            check_length(s)
            check_velocity(s)
            cases += 1
    s = Cavity("harmonic", 3, 1, 1, 2, levels=2)
    gap = trace(subtract(s.length(), s.velocity_harmonic()))
    require(gap == -6, "projected gauge trace")
    defect = s.defects(s.length())[0][2][2]
    require(defect == -3, "top-shell defect")
    return {"cases": cases, "trace_length_minus_velocity": str(gap),
            "q_defect": str(defect), "cutoff_ground": cutoff_ground(),
            "trial_without_dse": {str(k): drift(k) for k in (2, 3, 4)}}
