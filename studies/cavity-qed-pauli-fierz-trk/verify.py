"""Reproduce the exact study. Optional --kernel checks the compiled verifier."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import experiment
import operators
from polariton import certify, compare, require, validate


def tsv(values):
    return ("\t".join(map(str, values)) + "\n").encode("ascii")


def kernel_rows():
    # Use the actual finite matrix double commutator for each small (c,N).
    trk = {}
    for c, n in product((1, 2, 7, 65536), (1, 2, 5, 8)):
        hp, x, _, _, _ = operators.fock(n, c)
        matrix = operators.trk(x, hp)
        trk[c, n] = [c*row[j] for j, row in enumerate(matrix)]

    for m, c, lam in product((1, 2, 3, 65536), (1, 2, 7, 65536),
                             (0, 1, -2, 3, -7, 65535, -(2**27), 2**27)):
        cert = certify(m, c, lam)
        validate(m, c, lam, cert)
        omitted = compare(m, c, lam)["omitted"]
        s2 = cert.vp.r
        p_num, qp_num = 4*s2*cert.vp*cert.vp, 4*m*s2*cert.vp*cert.vq
        require(p_num.v == qp_num.v == 0, "irrational kernel row")
        fixed = cert.leading[0], cert.leading[-1], omitted, p_num.u, s2, qp_num.u
        for n in (1, 2, 5, 8, 65536):
            for j in ((0, n-2, n-1) if n == 65536 else range(n)):
                q = trk[c, n][j] if n < 65536 else c*(1-n*(j == n-1))
                values = (q, q-c) + fixed
                require(all(v.denominator == 1 for v in values), "fractional kernel row")
                yield (m, c, lam, n, j), tuple(map(int, values))


def run_kernel(path, data, *, check=False, reject=False):
    cmd = [str(path)] + (["--check"] if check else [])
    process = subprocess.run(cmd, input=data, capture_output=True, check=False, timeout=30)
    if reject:
        require(process.returncode == 1 and
                process.stderr == b"invalid row, certificate mismatch or I/O error\n" and
                not process.stdout, f"wrong rejection or sanitiser failure: {process.stderr!r}")
    else:
        require(process.returncode == 0 and not process.stderr, f"C error: {process.stderr!r}")
    return process.stdout


def validate_row(key, row):
    m, c, lam, n, j = key
    trk, defect, pivot, det, dropped, num, den, qp = row
    require(0 <= j < n and defect == (-n*c if j == n-1 else 0) and trk == c+defect,
            "Fock commutator")
    require(pivot == m+lam**2 and det == (m*c)**2 and dropped == det-m*(lam*c)**2,
            "integer minors")
    require(num == (m+c)**2 and den == num+m*lam**2 and qp == m*den+c*m*lam**2,
            "integer variances")


def kernel(path):
    rows = list(kernel_rows())
    for key, row in rows:
        validate_row(key, row)
    raw = b"".join(tsv(v) for _, v in rows)
    if path:
        actual = run_kernel(path, b"".join(tsv(x) for x, _ in rows))
        require(actual == raw, "Python and C differ")
        claims = b"".join(tsv(x+v) for x, v in rows)
        require(not run_kernel(path, claims, check=True), "unexpected checker output")
        for bad in (b"", b"1 2 3 4 0\n", b"1\t2\t3\t4\t4\n", b"9"*38,
                    b"0\t1\t1\t1\t0\n", b"1\t1\t-134217729\t1\t0\n",
                    b"1\t1\t0\t65537\t0\n", b"1\t1\t0\t1\t-1\n"):
            run_kernel(path, bad, reject=True)

    # The Python oracle uses the matrix rows above. Submit altered rows to
    # the C checker individually so an early failure cannot hide an acceptance.
    killed = Counter()
    oracle = dict(rows)
    for m, c, lam in product((1, 2, 3), (1, 2), (1, -2)):
        key = (m, c, lam, 5, 4)
        v = oracle[key]
        mutants = {"top_as_interior": (c, 0) + v[2:],
                   "reversed_commutator": (-v[0], -v[0]-c) + v[2:]}
        for name, bad in mutants.items():
            try:
                validate_row(key, bad)
            except ValueError:
                pass
            else:
                raise ValueError(f"accepted {name} for {key}")
            if path:
                run_kernel(path, tsv(key+bad), check=True, reject=True)
            killed[name] += 1
    key = (65536, 65536, -(2**27), 65536, 65535)
    for i in range(8):
        bad = list(oracle[key])
        bad[i] += 1
        if path:
            run_kernel(path, tsv(key+tuple(bad)), check=True, reject=True)
    return {"rows": len(rows), "tsv_sha256": sha256(raw).hexdigest()}, killed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", type=Path, help="executable built from cavity_qed_trk_cert.c")
    args = parser.parse_args()
    parity, rejected = kernel(args.kernel.resolve() if args.kernel else None)
    rejected.update(experiment.attacks())
    require(rejected.total() == 108, "mutation coverage")
    report = {"operators": operators.verify(), "oscillator": experiment.scan(),
              "binary64": experiment.binary64(), "kernel": parity,
              "mutants": {"rejected": dict(rejected), "total": rejected.total(),
                          "false_accepts": 0}}
    print(json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
