"""Exact scans, matched controls and deliberately inexact binary64 probes."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import sys

from operators import Cavity, identity, scale, subtract
from polariton import Root, certify, compare, require, validate

EPS = Q(1, 2**52)


def ablation(lam):
    """Absolute errors at m=c=1. Hold frequencies and the bilinear term fixed."""
    x = Q(lam)**2
    controls = compare(1, 1, lam)
    spin = Cavity("qubit", 3, 1, 1, lam)
    delta = subtract(spin.length(), spin.length(False))
    require(delta == scale(x/2, identity(6)), "qubit Rabi shift")
    result = {"lambda": str(lam), **{k: str(v) for k, v in controls.items()},
              "qubit_energy_error": str(delta[0][0]), "qubit_gt_eps": delta[0][0] > EPS,
              "relative_det_error": str(x), "det_gt_eps": x > EPS}
    if x >= 1:
        result["omitted_ground"] = "flat direction" if x == 1 else "unbounded below"
        return result

    # The dropped model has frequency product r=sqrt(1-x), sum sqrt(2+2r).
    # Its 4Vp² is (1+r)/2. The full value is 4/(4+x).
    r = Root(0, 1, 1-x)
    error = 4/(4+x) - (1+r)*Q(1, 2)
    require(error.sign() >= 0, "squared momentum error sign")
    # Compare sqrt(4+x) with sqrt(2+2r)+2 eps by two sign-safe squarings.
    a = 2+2*r
    b = 4+x-a-4*EPS**2
    energy_gt = b.sign() > 0 and (b*b-16*EPS**2*a).sign() > 0
    result.update(omitted_ground="stable", error_4vp2=error.triple(),
                  momentum_gt_eps=(error-EPS).sign() > 0, energy_gt_eps=energy_gt)
    return result


def scan():
    frequencies = (Q(1, 3), Q(1), Q(7, 4), Q(4))
    couplings = (0, Q(1, 2**28), Q(-1, 2**26), Q(1, 2**25), Q(1, 2**12),
                 Q(-2, 3), Q(3, 4), 1, Q(11, 10), 2, 9, 2**27)
    counts = Counter()
    digest = sha256()
    for m, c, lam in product(frequencies, frequencies, couplings):
        cert = certify(m, c, lam)
        validate(m, c, lam, cert)
        controls = compare(m, c, lam)
        counts["total"] += 1
        counts["strict_squeezing"] += (2*cert.vp-1).sign() < 0
        counts["scrambled_spectrum_changed"] += controls["scrambled_trace_change"] != 0
        counts["perturbed_unstable"] += controls["perturbed"] < 0
        counts["alternate_instability_differs"] += ((lam**2 > m) != (lam**2 > c))
        sign = (controls["omitted"] > 0) - (controls["omitted"] < 0)
        counts[{-1: "unstable", 0: "flat", 1: "stable"}[sign]] += 1
        row = (m, c, lam, *cert.leading, cert.discriminant, *cert.vp.triple(),
               *cert.vq.triple(), *cert.derivative.triple(), *controls.values())
        digest.update(("\t".join(map(str, row))+"\n").encode("ascii"))

    samples = [ablation(lam) for lam in (0, Q(1, 2**28), Q(1, 2**26), Q(1, 2**25),
                                        Q(1, 2**13), Q(1, 2**12), Q(3, 4), 1, 2, 16)]
    for key, first in (("det_gt_eps", 3), ("qubit_gt_eps", 3),
                       ("energy_gt_eps", 3), ("momentum_gt_eps", 5)):
        require([row[key] for row in samples[:7]] == [i >= first for i in range(7)],
                "unexpected epsilon crossover")
    detuned = compare(4, 1, Q(3, 2))
    # Mixing d = λ²m with b² = λ²cm² breaks completion off resonance.
    m, c, lam = 4, 1, Q(3, 2)
    mixed = (m*m + m*lam**2)*c*c - lam**2*c*m*m
    require(mixed == -11 and detuned["pf"] == 16, "mixed normalisations")
    detuned["mixed"] = mixed
    example = certify(1, 1, 1)
    return {"grid": dict(counts), "grid_sha256": digest.hexdigest(),
            "epsilon": str(EPS), "resonance": samples,
            "unit_example": {"omega_squared": [x.triple() for x in example.modes2],
                             "vp": example.vp.triple(), "vq": example.vq.triple(),
                             "shift": example.shift.triple(), "slope": example.derivative.triple()},
            "detuned": {k: str(v) for k, v in detuned.items()}}


def float_disc(lam):
    trace = 2.0 + float(lam)**2
    return trace*trace - 4.0


def binary64():
    """No value calculated in this probe is used as a physical certificate."""
    require((sys.float_info.radix, sys.float_info.mant_dig, sys.float_info.rounds)
            == (2, 53, 1) and sys.float_info.epsilon == EPS, "requires binary64 nearest")
    lam = 2**27
    rounded = 1.0 + float(lam)**2
    data = []
    for c in (1, 4):
        cert = certify(1, c, lam)
        validate(1, c, lam, cert)
        length = rounded*c*c - (float(lam)*c)**2
        shear = float(lam)/c
        velocity = ((1.0+shear**2)-shear**2)*c*c
        require(length == 0 and velocity == (0 if c == 1 else 16), "gauge witness")
        data.append(dict(c=c, exact=int(cert.leading[-1]), length=int(length),
                         velocity=int(velocity)))
    weak = Q(1, 2**28)
    disc = certify(1, 1, weak).discriminant
    require(disc > 0 and float_disc(weak) == 0.0, "lost splitting")
    return dict(strong_lambda=lam, exact_pivot=1+lam**2, rounded_pivot=int(rounded),
                determinants=data, weak_lambda=str(weak), exact_discriminant=str(disc),
                rounded_discriminant=0)


def attacks():
    rejected = Counter()
    for k in range(28, 40):
        lam = Q(1, 2**k)
        cert = certify(1, 1, lam)
        validate(1, 1, lam, cert)
        lost = Q(float_disc(lam))
        h = cert.h
        omitted = ((Q(1),) + h[0][1:],) + h[1:]
        mutants = {
            "dropped_dse": replace(cert, h=omitted, leading=(1,)+(1-lam**2,)*3),
            "wrong_minor": replace(cert, leading=cert.leading[:-1]+(1+lam**2,)),
            "binary64_discriminant": replace(cert, discriminant=lost),
            "anti_squeezed": replace(cert, vp=cert.vp+lam),
            "positive_slope": replace(cert, derivative=-cert.derivative),
            "reversed_modes": replace(cert, modes2=cert.modes2[::-1]),
            "wrong_product": replace(cert, vq=cert.vq+lam),
        }
        for name, bad in mutants.items():
            require(bad != cert, "unchanged mutant")
            try:
                validate(1, 1, lam, bad)
            except ValueError:
                rejected[name] += 1
            else:
                raise ValueError(f"accepted {name} for lambda={lam}")
    return dict(rejected)
