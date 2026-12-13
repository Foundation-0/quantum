# Which part of a cavity calculation broke the sum rule?

With three photon states the photonic momentum variance in the ground
state of a qubit coupled to a cavity can reach
$24/43$, above the vacuum value $1/2$. Restoring the dipole self-energy (DSE)
moves its ground energy from $-3/2$ to $3$ and leaves the variance exactly
where it was. The energy and the sum rule are sensitive to different omissions.

The starting point is Kurt R. Brorsen's [*Vacuum-Field Squeezing by Molecules
in Optical Cavities: An Exact Bound and Linear-Response Theory*](https://arxiv.org/abs/2610.26732v2), especially equations
(4)–(11) and (14), and the [photon Thomas–Reiche–Kuhn sum rule](https://doi.org/10.1515/nanoph-2020-0433).
Brorsen derives the squeezing ceiling and the frequency derivative in the full
photon space. Here we can check the oscillator case exactly, change the
Hamiltonian or its projection, and identify the step at which the derivation fails.

## Reproduce the calculation

Run the following from this directory with Python 3.10 or later. The Python calculation uses only the standard library.

```sh
python3 -I -B verify.py > verification.json
sha256sum -c verification.sha256
```

`./check.sh` also runs the C and Lean checks. It needs Linux, Bash,
a C11 compiler with `__int128` and sanitiser support, and
`lean` and `leanchecker` on the path. It measures RSS with GNU time
when available and otherwise uses Python's system resource counters.
Tested with GCC 16.2 and Lean 4.36.0.
The report uses rational strings and triples $[u,v,r]$ for $u+v\sqrt r$.
Only the deliberate binary64 probes use floating point in the physics checks.

## What the cutoff changes

Take $\hbar=1$, photon frequency $c>0$, and dimensionless quadratures $q,p$.
The length Hamiltonian, with the photon zero point included, is

$$
H_L=H_m+c(a^\dagger a+1/2)+\lambda\sqrt c\,\mu q+\lambda^2\mu^2/2.
$$

[The operator code](src/operators.py) uses $f_j=(a^\dagger/\sqrt{2c})^j|0\rangle$
with squared norm $j!/(2c)^j$. The Gram weights matter. In this basis
$Y=q/\sqrt c$ and $D=i\sqrt c\,p$ are rational and $D$ is skew-adjoint.
Let $B=N|N-1\rangle\langle N-1|$ in normalised notation. Compressing to
$N$ states gives $[D,Y]=I-B$. For the square of the compressed dipole,

$$
2(H_L-H_m)=-D^2+(cY+\lambda\mu)^2+cB.
$$

The boundary term restores the projected free energy. Projecting the square
of a harmonic dipole onto $M$ levels adds a further $\lambda^2 B_m/2$ to
this doubled expression, where $B_m=M|M-1\rangle\langle M-1|$.
Both corrections are positive semidefinite. The code checks the identity and eliminates
the Gram-weighted matrix by exact Schur complements.

In the full photon space both double commutators equal $cI$, so their
ground-state energy-weighted transition sums each equal $c/2$.
Write $T_A=[A,[H_L,A]]$. With tensor identities implicit, the defects are

$$
T_q-cI=-cB,\qquad T_p-cI=-cB-\lambda\mu[D,B].
$$

Thus the last $q$ row has diagonal value $(1-N)c$ and defect $-Nc$.
The momentum defect also reaches the adjacent shell. **The DSE commutes
with both photon quadratures.** Deleting it cannot repair either defect.
For a compressed dipole squared, $T_\mu=[\mu,[H_m,\mu]]$. Projecting the
harmonic square adds $\lambda^2[\mu,[B_m,\mu]]/4$. No finite commutator
can equal a positive multiple of the identity because its trace vanishes.

For the opening example use $H_m=\mathrm{diag}(0,3/2)$, $\mu=\sigma_x$,
$c=1$, $\lambda=3$, $N=3$. The vector
$|g\rangle f_0-(4/3)|e\rangle f_1+|g\rangle f_2$
lies in the kernel of $H_L-3I$, which is positive semidefinite of rank five.
Squaring the compressed momentum gives $24/43$. Measuring the full $p^2$
in this state adds $\langle B\rangle/2$ and gives $75/86$.

Every fixed finite matrix has a lower bound. To see the drift as coupling
grows, choose the same spin in a $\mu=1$ state, integer $\lambda>0$,
$N=1+\lambda^2$ and photon coefficients $(-\lambda)^j/j!$ in the $f_j$ basis.
The penultimate probability is twice the last, so the top probability
$t\le1/3$. Without DSE the trial energy is
$5/4-\lambda^2(1-t)/2\le5/4-\lambda^2/3$. This is a variational bound
along growing cutoffs. Instability at a *fixed* coupling below refers to
untruncated harmonic matter.

## Two ways to project a gauge transformation

For a harmonic dipole $X=\mu=\sqrt m\,x_m$ of frequency $m>0$ the length
potential and kinetic matrices in canonical coordinates $(X,Y)$ are

$$
K=\begin{pmatrix}m+\lambda^2&\lambda c\\\lambda c&c^2\end{pmatrix},
\qquad T=\mathrm{diag}(m,1).
$$

The Power–Zienau–Woolley transformation $U=\exp(-i\lambda X P_Y/c)$
sends $Y$ to $Y-\lambda X/c$ and $P_X$ to $P_X+\lambda P_Y/c$ under
$U H_L U^\dagger$. [The oscillator code](src/polariton.py) checks the
symplectic identity and the full quadratic forms in both gauges. Since
$U$ fixes $X$, deleting the length DSE also subtracts $\lambda^2X^2/2$
from its velocity image. Deleting the velocity $A^2$ term is a different
experiment.

Project each gauge independently at $M=2,N=3,m=c=1,\lambda=2$ and the
length trace minus the velocity trace is $-6$. No unitary on those six
states relates the two projections. Conjugating an already finite matrix
would preserve its trace.

`Cavity` supports a qubit, a three-level ladder, a three-level $\Lambda$
system and harmonic matter. `length` and `velocity_minimal` give rational
matrices. The latter takes the diamagnetic strength explicitly because a
finite transition table cannot determine it. The harmonic value is $m$.
For the finite spins the tests use $4m$ as a control. If the finite spin
itself is the starting Hamiltonian, `velocity_polynomial` instead transforms
it before projecting photons. Its dipole eigenvalues are in $\{-1,0,1\}$.
Normal ordering yields rational matrix coefficients of
$t^k$ with $t=\exp(-\lambda^2/(4c))$, $k=0,1,4$. This Gaussian generally
lies outside the rationals and remains symbolic.

## Stability and squeezing

In unit-mass coordinates the squared frequencies are the eigenvalues of
$T^{1/2}KT^{1/2}$. Put $d=m\lambda^2$. The matter diagonal is $m^2+d$
and the off-diagonal has square $dc^2$. The determinant is $m^2c^2$
for every coupling. Omitting DSE gives $(m^2-d)c^2$, which vanishes at
$\lambda^2=m$ and becomes negative above it.

The alternative coupling label $\ell=\lambda\sqrt{c/m}$ gives
$d=\ell^2m^2/c$ and the same threshold reads $\ell^2=c$.
Mixing the diagonal from the first convention with the off-diagonal
from the second can manufacture an instability. At $m=4,c=1$ and numerical
coupling $3/2$, the mixed determinant is $-11$. Each consistent full
determinant is $16$. The two omitted determinants are $7$ and $-20$
because the same number now describes different physical couplings.

Let $L=m^2+c^2+d$ and $S=\sqrt{(m+c)^2+d}$. Then

$$
\Omega_\pm^2=\frac{L\pm\sqrt{L^2-4m^2c^2}}{2},
\qquad \Omega_++\Omega_-=S.
$$

The principal square root $R=(TK+mcI)/S$ squares to $TK$. The position and
momentum covariances are $R^{-1}T/2$ and $T^{-1}R/2$. Rescaling the
photon entries gives

$$
V_p=\frac{m+c}{2S}\le\frac12,\qquad
V_q=\frac{m(m+c)+d}{2mS}\ge\frac12,\qquad
4V_qV_p=1+\frac{cd}{mS^2}.
$$

The checker also reconstructs $V_p$ from the two photon spectral weights
and checks their second frequency moment $c^2$. For the vacuum-subtracted
shift $\Delta E_0=(S-m-c)/2$, differentiating at **fixed physical coupling**
gives $\partial_c\Delta E_0=V_p-1/2\le0$. The independent Hellmann–Feynman
calculation evaluates $\lambda\langle XY\rangle+c\langle Y^2\rangle-1/2$.

## Matched controls and precision

[The scan](src/experiment.py) checks all leading minors by fraction-free
Bareiss elimination in both gauges. All 192 full cases are positive.
Without DSE, 120 are stable, eight have a flat direction and 64 are
unbounded below. Reversing the coupling preserves the spectrum. Swapping
the two potential diagonals at fixed kinetic matrix changes 144 spectra
while preserving the determinant. Increasing only the off-diagonal by
a factor of $5/4$ makes 52 cases unstable.

At $m=c=1$ set $x=\lambda^2$ and $\epsilon=2^{-52}$. Compare absolute
errors in these units, with the determinant error relative to the full
determinant. For $0\le x<1$ the last two errors below increase strictly,
so setting each expression equal to $\epsilon$ specifies its crossover.

| Quantity | Error from omission | Last sample with error $\le\epsilon$ | First sample above |
|---|---|---|---|
| Harmonic determinant | $x$ | $2^{-26}$ | $2^{-25}$ |
| Qubit ground energy | $x/2$ | $2^{-26}$ | $2^{-25}$ |
| Harmonic ground energy | $(\sqrt{4+x}-\sqrt{2+2\sqrt{1-x}})/2$ | $2^{-26}$ | $2^{-25}$ |
| Harmonic $4V_p^2$ | $4/(4+x)-(1+\sqrt{1-x})/2$ | $2^{-13}$ | $2^{-12}$ |

The sample columns give coupling magnitudes. Every qubit–cavity gap is unchanged
since $\mu^2=I$. At $x\ge1$ the omitted oscillator has no normalisable
ground state, so the report leaves its variances undefined.

At $m=c=1,\lambda=2^{27}$, binary64 rounds $2^{54}+1$ to $2^{54}$,
turning the exact determinant $1$ into $0$. At $c=4$ the same evaluation
returns $0$ in length gauge and $16$ in velocity gauge. Both exact answers
are $16$. At resonance with $\lambda=2^{-28}$ the rounded discriminant
vanishes although its exact value is $4x+x^2>0$.

## What is verified

- [C11](src/cavity_qed_trk_cert.c) reads tab-separated integers
  `m c lambda N j`, with $1\le m,c,N\le65536$, $|\lambda|\le2^{27}$ and
  $0\le j<N$. It emits the $q$ sum, its defect, the first potential pivot,
  both determinants, $(m+c)^2$, $S^2$ and $(m+c)(m(m+c)+d)$.
  `--check` expects the eight claims appended to the inputs. `--bench`
  measures 20 million in-memory verifications on 1,024 records, excluding
  parsing. The optimised run must sustain 20 million per second.
- [Python](verify.py) compares 2,432 rows byte for byte with each C build
  in three isolated modes. The 108 altered certificates span nine faults
  including a hidden top shell, reversed commutator and rounded discriminant.
  Each run also checks valid controls. The C builds receive the 24 altered
  Fock rows plus separate parser and field tests.
- [Lean](lean/CavityQedTrkCert.lean) checks 16 public theorems and nine
  arithmetic lemmas with empty axiom lists. The proofs cover the cleared
  polynomial inequalities, ladder rows and integer rounding in the
  relevant binade. The operator and covariance derivations above supply
  the interpretation of those polynomials. The script runs
  `leanchecker --fresh CavityQedTrkCert` and checks peak RSS below 250 MiB.
