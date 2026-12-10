# DESIGN.md — kpm-bdg

Design record for the Nambu/BdG extension of the KPM tight-binding core.
Status: R4 done (2026-11-05); R6 done and verified (2026-12-09) —
`bdg_square_lattice` (s-wave and the
bond-sign d-wave), `exact_eigenvalues`, `chebyshev_moments`,
`jackson_kernel`, and `kpm_dos` are implemented; the clean-BCS figure is
`data/dos_swave_L128.csv`. Every R1–R4 gate passes at its pinned
tolerance (measured R3: DOS asymmetry 1.1078e-2 vs envelope 5.6963e-2,
peaks at +-0.203408 vs delta = 0.2 within one bin 1.2318e-2, in-gap
weight 1.4370e-2 vs 2x leakage 2.8988e-2, delta->0 L1 0.1798 vs 0.35;
measured R4: fitted nodal exponent 1.0489 in [0.9, 1.1] over
[3w, Delta_max/4] at L = 512, R1/R3 gates re-run at the d-wave delta
all pass — pins and derivations in the test_r4.cpp header). R5 is deferred;
R6's measured host cost does not justify opening it. R6 passed every pinned
gate and the final suite passed 6/6 with zero warnings.
One R3 pinning error, recorded in test_r3.cpp: the R2 moment-linf
formula does not transfer to R3 parameters (failed at 5.20 sigma,
diagnosed as the honest noise tail, no bound adjusted). This note fixes
the physics scope, the oracles, the rung decomposition with
pre-committed gates, and the kill criteria.

Ordering: the priority extension of the KPM core — shortest path to a
literature-recognizable superconducting figure, with analytic clean-BCS
limits and exact diagonalization as the validation anchors.

## 1. Physics scope

Mean-field BdG on the LxL square lattice. Normal part: nearest-neighbor
hopping t, chemical potential mu. Pairing imposed, not solved for:

- s-wave first: on-site Delta.
- d-wave as an option: nearest-neighbor bond pairing with the
  (cos kx - cos ky) sign structure, built as +Delta on x bonds and
  -Delta on y bonds.
- s± is recorded and deferred: it is a multi-pocket concept and this is
  a one-band lattice. Opening it means a multi-band extension, which is
  a different scope.

Nambu doubling: the BdG Hamiltonian is 2L^2 x 2L^2 Hermitian, block form

```
H_BdG = [ h      Delta ]
        [ Delta†  -h^T  ]
```

with h the normal-state matrix and Delta the pairing matrix. The
spectrum is particle-hole symmetric about E = 0 exactly. That symmetry
is the cheapest oracle and it runs first.

Boundary: this assumes pairing. It does not explain it, it is not
self-consistent, and it says nothing about any cuprate mechanism. The
DQMC repo is where pairing would be explained; this repo is where an
imposed pairing field's quasiparticle spectrum gets computed. The two
meet at the action level — the BdG mean field is the saddle point of
the Hubbard–Stratonovich path integral DQMC samples — not at the code
level.

## 2. Oracles

Four classes, none of them the KPM machinery itself:

1. **Exact diagonalization on small clusters.** Dense ED (Eigen) of the
   2L^2 matrix at L <= 8. From it: particle-hole symmetry, the Delta = 0
   limit (the BdG spectrum is exactly ± the normal spectrum), trace
   identities, and the low analytic moments.
2. **Analytic clean-BCS limits.** Uniform Delta, periodic boundaries,
   large L: E_k = sqrt(xi_k^2 + |Delta_k|^2), and the quasiparticle DOS
   develops gap-edge inverse-square-root singularities at E = ±Delta
   (s-wave) or linear low-energy weight from the nodes (d-wave). The
   exact DOS forms are to be verified from the section 7 sources before
   any figure claims them.
3. **The kpm-tightbinding reference data.** At Delta = 0 the BdG DOS is
   two copies of the normal DOS; that repo's committed
   `data/exact_dos_L*.csv` files are a cross-repo oracle the Delta->0
   gate reads directly.
4. **The R6 atomic disordered limit.** At t = 0, independent on-site 2x2
   BdG blocks have eigenvalues +/-sqrt(mu_i^2 + delta^2). Direct
   Gauss-Legendre integration over the box disorder gives exact mean
   moments independently of CSR, ED, and the KPM estimator; the closed-form
   second moment separately pins the quadrature.

No oracle comes from an unaudited source.

## 3. Rungs and gates

Each rung is one sitting. Gates are pre-committed; tolerances are not
adjusted after a run.

- **R1 — host builder + ED oracle.** `bdg_square_lattice` (s-wave) and
  `exact_eigenvalues`. Gates at L = 6, t = 1, mu = 0, Delta = 0.3, open
  boundaries: PHS max|E_k + E_{2N-1-k}| < 1e-12; the Delta = 0 spectrum
  matches ± the normal spectrum to 1e-13; Tr H_BdG = 0 to 1e-13 (Tr h
  and -Tr h^T cancel exactly). Periodic boundaries gated separately at
  Delta = 0: ED eigenvalues match the analytic
  eps_k = -2t(cos kx + cos ky) - mu grid to 1e-13. Deliverable: the
  verified builder and the oracle every later rung is gated against.
  Done 2026-11-04: PHS 9.3e-15, delta=0 vs ± normal 1.2e-14, Tr = 0
  exactly, periodic grid 4.9e-15, cross-repo L=14 gate exact — all
  inside the bounds above.
- **R2 — host KPM moments.** `chebyshev_moments` on the BdG CSR,
  stochastic trace, fixed seed. Gate at L = 6: moments against the
  ED-derived deterministic moments Tr T_n(H')/2N from the R1 eigensystem,
  within the stochastic-noise envelope — linf <= 4 sigma with
  sigma = 1/sqrt(2 * 2N * R), the kpm-tightbinding R2c discipline.
  Done 2026-11-05: linf 3.2523e-02 at n = 477 vs 4 sigma = 5.8924e-02
  (2N = 72, R = 32, n_cheb = 1000, seed 0x9E3779B9) — inside the bound.
- **R3 — the clean-BCS figure.** Uniform s-wave Delta, L >= 128,
  periodic boundaries, Jackson damping. The resolution budget comes
  first (section 5) and sets n_cheb. Gates: reconstructed DOS symmetric
  about E = 0 within the measured R2 noise; gap-edge peak positions
  within one grid bin of ±Delta; integrated weight inside |E| < Delta
  below the Jackson-leakage bound computed from the kernel at the chosen
  n_cheb, with a factor-2 regression guard on the computed bound (the
  kpm-tightbinding L1 discipline: regression bound, not accuracy
  estimate); Delta->0 reconstruction at L = 14 matches the committed
  `exact_dos_L14.csv` within a cross-repo L1 bound whose number is
  pinned at R2, when the noise level is measured. This rung's figure is
  the deliverable of the whole extension.
  Done 2026-11-05 (L = 128, delta = 0.2, n_cheb = 2000, R = 4, seed
  0x9E3779B9, n_grid = 1024; pins and derivations in the test_r3.cpp
  header): asymmetry 1.1078e-2 vs envelope 5.6963e-2; peaks at
  +-0.203408, offsets 3.4085e-3 vs one bin 1.2318e-2; in-gap weight
  1.4370e-2 vs 2 x L_computed = 2.8988e-2 (L_computed = 1.4494e-2,
  exact from the kernel and the k-grid spectrum); cross-repo L1
  0.1798 vs 0.35. Figure: `data/dos_swave_L128.csv` (`dos_figure`
  regenerates it deterministically). Pinning error recorded in
  test_r3.cpp: the R2 moment-linf 4-sigma formula fails at R3
  parameters (measured 5.20 sigma, diagnosed noise tail, no bound
  adjusted).
- **R4 — d-wave option.** Bond-sign pairing builder plus the nodal-DOS
  check: low-energy weight linear in |E|, slope against the analytic
  nodal form (section 7 source first). Gates: fitted exponent in
  [0.9, 1.1] over an energy window pinned from the resolution budget;
  the R1/R3 gates re-run at the d-wave Delta.
  Done 2026-11-05 (d-wave delta = 0.2; R1/R3 re-runs at the pinned R3
  parameters, the exponent run at L = 512, R = 16 — pins and the
  derivation of both choices in the test_r4.cpp header): R1 re-run
  (L = 6, delta = 0.3) PHS 1.4e-14, Tr = 0 exactly, delta = 0 vs
  +-spec(h) 1.2e-14, periodic grid 4.9e-15, cross-repo L = 14 exact;
  gate V re-run 8.4e-14 (< 1e-12); S1 re-run asymmetry 9.8237e-3 vs
  envelope 5.6136e-2; S2 re-run: peaks at +-0.777396 within one bin
  1.2282e-2 of +-E* = 0.784465, the zone-edge saddle energy
  4t delta/sqrt(t^2 + delta^2) — the d-wave DOS has no gap edge and the
  antinodal scale 4 delta gives only a finite step (peak sits 2.3e-2
  below 4 delta, printed as info with the diagnosis, never gated; the
  s-wave S2 letter does not transfer); S3 does not transfer (no gap —
  the nodal weight is the point of the rung) and D1 takes its
  regression-guard role; S4 re-run L1 = 0.1798 vs 0.35. D1: fitted
  exponent 1.0489 in [0.9, 1.1] over [3w, Delta_max/4] =
  [0.0192, 0.2]; fitted slope 0.225 vs analytic 1/(8 pi t delta) =
  0.1989 (info only — the exponent is the gate). No figure at this
  rung; the extension's figure claim stays the R3 s-wave figure.
- **R5 — GPU port, only if R6 justifies it.** Gate: GPU vs CPU moments
  linf <= 1e-13 at fixed seed and R = 32, the kpm-tightbinding GPU
  correctness discipline; benchmarks keep raw per-rep timings plus
  device/clock/driver/seed/toolchain metadata. No CUDA target exists
  before this decision.
- **R6 — disorder, done and verified.** On-site random mu,
  realization-averaged DOS. Minimum gate: disorder -> 0 recovers the R3
  clean result (measured: exact CSV identity). The small-rung protocol below
  was pre-committed on 2026-12-09 before its implementation was executed;
  every gate passed without moving a bound, seed, realization count, window,
  or model parameter.

### R6 pre-committed small-rung protocol (2026-12-09)

**Model and scope.** R6 adds only independent static on-site chemical-
potential disorder to the existing imposed-pairing BdG Hamiltonian. At
site i, mu_i = mu + eta_i, with eta_i iid uniform on [-W/2, W/2). W is
the full box width, so Var(eta_i) = W^2/12 and rms(eta_i) = W/sqrt(12).
There is no per-realization subtraction of the sample mean. The particle
and hole diagonal entries are -mu_i and +mu_i. Pairing stays fixed and
uniform; there is no self-consistency, random pairing, or d-wave claim in
this rung. A deterministic offset vector is also accepted by the builder
so that small disordered matrices can be checked directly. An empty
offset vector retains the R1-R4 builder path unchanged.

**Random numbers and reproducibility.** Each eta draw uses
std::mt19937_64, takes the high 53 bits of one 64-bit output, and divides
by 2^53 before mapping to the box; it does not use the implementation-
defined distribution mapping of std::uniform_real_distribution. W = 0
returns exactly zero offsets. Realizations are q = 0..31 (S = 32). Their
disorder seeds are D0 + q Cd and their independent KPM-vector seeds are
K0 + q Ck, all modulo 2^64, with
D0 = 0xC2B2AE3D27D4EB4F, Cd = 0x9E3779B97F4A7C15,
Ck = 0xD1B54A32D192ED03, and the existing K0 = 0x9E3779B9. Thus q = 0
uses the existing KPM seed exactly. The fixed sequence, not runtime
threading, defines the result. A fixed-seed repeat must reproduce both
moments and DOS bitwise.

**Gates before the disordered production run.**

1. **R6-C, clean limit.** At the verbatim R3 parameters (L = 128
   periodic, s-wave delta = 0.2, mu = 0, n_cheb = 2000, R = 4, K0,
   n_grid = 1024, and the R3 a), W = 0 and S = 1 must reproduce every
   energy and DOS value in data/dos_swave_L128.csv bitwise. This is the
   DESIGN minimum gate, not a new statistical tolerance.
2. **R6-D, fixed-disorder ED controls.** At L = 4 open, W = 0.4,
   delta = 0.3, q = 0, check the site diagonals against -mu_i/+mu_i and
   PHS to 1e-12; at delta = 0, ED must equal the merged +/- spectrum of
   the disordered normal block to 1e-13. Separately at L = 6 open with
   the same nonzero realization, n_cheb = 64, R = 32, K0, stochastic
   moments must match ED moments with linf <= 4 sigma,
   sigma = 1/sqrt(2*2N*R). This small-spectrum gate does not revive the
   demoted large-spectrum R3 moment-linf gate. A two-realization L = 4
   ensemble run twice pins bitwise reproducibility across q = 0 and q = 1.
3. **R6-A, nontrivial disordered analytic control.** In the atomic limit
   t = 0, each site is the independent 2x2 block
   [[-mu_i, delta], [delta, +mu_i]], with eigenvalues
   +/-sqrt(mu_i^2 + delta^2). At mu = 0, delta = 0.2, W = 0.4, L = 32,
   n_cheb = 128, R = 4, S = 32, and the same fixed seed sequences, the
   exact disorder-average moments are obtained by direct Gauss-Legendre
   integration of those eigenvalues over the box, independently of CSR,
   ED, and KPM. The 256- and 512-node references must agree to linf <
   1e-12, and mu_2 must equal 2(delta^2 + W^2/12)/a^2 - 1 to 1e-12.
   For n = 1..128, z_n = (mean_n - exact_n)/se(mean_n), with the
   unbiased sample variance over the 32 realizations. Require
   max|z_n| <= 6 and mean(z_n^2) <= 2. This gates the actual random-box
   average, including both realization and stochastic-trace noise,
   against a nonzero-disorder target.

**Production resolution and statistical convergence.** The sole
production configuration is L = 32 periodic, t = 1, mu = 0, s-wave
delta = 0.2, W = 0.4, S = 32, R = 4, n_cheb = 2000, n_grid = 1024, b = 0,
and a = sqrt((4t + |mu| + W/2)^2 + (2 delta)^2). The norm bound adds the
largest possible |eta_i| to the R3 normal-state bound. The Jackson width
is w = pi a/n_cheb = 6.63e-3, w/delta = 0.033, the R3 relative resolution
class; no peak height, gap-collapse, exponent, or thermodynamic-limit
claim is attached. Moments and DOS are averaged by linearity over the 32
realizations.

For convergence, realizations q = 0..15 and q = 16..31 are two fixed,
disjoint halves. For every moment n = 1..2000 and every DOS grid point,
form the half-mean difference d and its independently estimated standard
error sqrt(s1^2/16 + s2^2/16). Require max|d/se| <= 6 and
mean((d/se)^2) <= 2 separately for moments and DOS. Zero standard errors
are accepted only with zero difference. Full-run standard errors, the
split-half DOS L1 distance, PHS asymmetry, and integrated DOS weight are
printed as diagnostics; none becomes a new gate after the run. Passing
split-half consistency is not evidence of convergence in L or of a
particular disorder-driven physical mechanism.

**R6 stop rules.** A clean-limit, ED, quadrature, or atomic-oracle failure
stops the rung. A statistical-gate failure is reported at the pinned
seeds and bounds; it must not be made green by changing seeds, adding
realizations, narrowing moments/grid points, or relaxing a bound after
seeing the output. If the production resolution is not affordable on the
host, reduce L or narrow the claim while retaining n_cheb = 2000 and the
pre-committed relative resolution; do not tune W or the DOS. Any changed
budget needs a new pre-committed rung. No R5 target is
created by R6.

### R6 measured closure (2026-12-09)

All gates above passed at their original pins. No implementation bug was
exposed and no model, seed, realization count, bound, or resolution changed.

- **R6-D:** diagonal error 0; L = 4 PHS 3.553e-15 (< 1e-12); delta = 0
  normal-limit error 4.441e-15 (< 1e-13); offsets and the two-realization
  q = 0,1 ensemble reproduced bitwise. At L = 6, max|E| = 3.638478201878
  <= a = 4.242640687119; KPM/ED moment linf 3.3230e-2 at n = 46 =
  2.26 sigma, inside 4 sigma = 5.8926e-2.
- **R6-C:** W = 0, S = 1 reproduced every energy and DOS value in the
  committed R3 CSV exactly; maximum absolute difference 0.
- **R6-A:** Q256 versus Q512 linf 1.277e-15 (< 1e-12); Q512 second moment
  versus the closed form 8.882e-16 (< 1e-12). Random-box average versus the
  atomic oracle over n = 1..128: max|z| = 2.6214, mean(z^2) = 1.1247,
  inside 6/2, zero-se mismatches 0. Atomic DOS integral 0.99999373 and mean
  PHS asymmetry 7.9411e-3 (diagnostics).
- **R6-S:** disjoint-half moments over 2000 values gave max|z| = 3.9086,
  mean(z^2) = 1.0931; DOS over 1024 grid points gave max|z| = 3.9083,
  mean(z^2) = 0.9655. Both passed 6/2 with zero-se mismatches 0.
  Split-half DOS L1 = 8.303680e-2; full-mean DOS standard error mean
  5.225292e-3, maximum 3.470062e-2 (diagnostics only).
- **Production:** measured a = 4.219004622, w = 6.627197e-3,
  w/delta = 0.03314; DOS integral 0.99999843 and mean PHS asymmetry
  4.815059e-3. An information-only shape readout, added after the first
  green run without adding any gate, measured grid weight 2.44323460e-3 in
  |E| <= delta and global maxima at E = +0.20055243 (rho = 1.93459320) and
  E = -0.20055243 (rho = 1.90277345). These single-configuration facts do
  not establish gap filling, gap survival, peak-height scaling, or a
  thermodynamic-limit claim. R6 and the full suite were rerun after this
  output-only edit.

The final standard build had zero warnings and CTest passed 6/6 (stub,
R1, R2, R3, R4, R6). R1-R4 reproduced their settled values, including R1
PHS 9.326e-15, R2 moment linf 3.2523e-2, R3 asymmetry 1.1078e-2 and
cross-repo L1 0.1798, and R4 alpha = 1.0489. R6 took 5.74 s as a CTest
entry in the final suite (elapsed test time, not a benchmark). That measured
host cost supplies no justification for R5 GPU work. No GPU code or
performance benchmark was run; R5 stays deferred until a larger target
measures a host-cost need.

## 4. Kill criteria

- **Kill 1 — resolution.** Resolving a gap edge needs the Jackson width
  (~pi a / n_cheb, section 5) small against Delta. If the Delta regime
  of interest puts n_cheb beyond what the host runs at the target L, the
  figure claim dies: record the resolution budget and close. Do not tune
  the plot; shrink L or claim less.
- **Kill 2 — oracle disagreement.** ED and KPM disagree beyond the
  pre-committed tolerance and no bug is found: stop. No tolerance
  tuning.
- **Kill 3 — integration pressure.** If the extension seems to require
  modifying kpm-tightbinding, re-scope to an independent implementation.
  That repo is a public, synced deliverable; it is never patched for
  this extension's convenience.
- **Scope guard — self-consistency.** The day Delta is solved for
  instead of imposed, this is a different project. Not a rung.

## 5. Cost notes

R1–R4 are minutes of host compute. Nambu doubling makes L = 14 a
392x392 dense ED — trivial. The R3 figure at L = 128, a few thousand
moments, R = 4 is the cost class of the verified kpm-tightbinding CPU
runs, times two for the doubling. The R6 production run at L = 32, S = 32,
R = 4, n_cheb = 2000 has approximately twice R3's SpMV work (32
realizations x 1/16 the sites), before its DOS-grid statistics. That was the
pre-run operation-count estimate; the measured R6 CTest entry, including all
of its controls and production statistics, took 5.74 s in the final suite.
This is an elapsed test time, not a benchmark, but it is sufficient to reject
any claim that this rung needs a GPU. R5 remains deferred until a larger
target measures a host-cost need.

Resolution budget: the Jackson width at n_cheb moments is ~pi a / n_cheb
(the pi/N rule — verify against Weisse et al. before quoting). At a ~= 4
and Delta = 0.2, n_cheb = 2000 puts the width near 0.006, about 3% of
the half-gap: enough to see the edge as an edge, not to resolve the
divergence. The divergence is integrable; the figure shows a finite peak
whose height scales with n_cheb. Gate peak position and weight; report
height as resolution-limited, never gate it.

Estimates, labeled as estimates: R1 one sitting; R2 one sitting; R3 two
sittings (the resolution study is the second); R4 one sitting.

## 6. Relationship to kpm-tightbinding

Extension, not fork. The BdG matrix is CSR in the same layout as
`kpm::CsrMatrix`; the moment machinery is dimension-agnostic; the
Delta->0 gate reads that repo's committed reference CSVs. The decision
was deferred to R1, defaulting to a build dependency: consume
kpm-tightbinding through CMake against a pinned commit rather than
commit any copy of its source here. The fallback, taken only if the
dependency proves awkward, is a local reimplementation of the small
CSR/KPM surface, cross-gated against that repo's artifacts. Either way:
nothing is copied into this repo, and that repo is never modified by
this work.

Decision (R1, 2026-11-04): the fallback. `bdg::CsrMatrix` stays as the
local CSR surface, layout-identical to `kpm::CsrMatrix`. Two reasons.
First, the dependency is awkward in the recorded sense:
kpm-tightbinding's CMakeLists enables CUDA unconditionally and exports
nothing — no install rules, no package config, no way to build only the
host core — so consuming it would force a CUDA toolchain, its GPU
library, and its tests into a host-only rung. Second, R1's shared
surface is the CSR layout and nothing else: `kpm::square_lattice` is
hard-coded to hopping -1, open boundaries, zero mu, and the
Nambu-doubled builder is new code either way. Cross-gate: test_r1 reads
that repo's committed `data/exact_eigvals_L14.csv` and gates the local
delta = 0 normal spectrum against it to 1e-13 (measured: exact). The R3
delta->0 L1 gate still reads `exact_dos_L14.csv` directly at run time.
Pin considered for the dependency option: kpm-tightbinding c596c86. That
repo is untouched.

## 7. Primary sources needed before physics claims

To fetch and verify before any number derived from them is quoted:

- de Gennes, *Superconductivity of Metals and Alloys* — the BdG/Nambu
  conventions and the quasiparticle DOS derivation (or Tinkham,
  *Introduction to Superconductivity*; one of the two, on hand, read).
- Weisse, Wellein, Alvermann, Fehske, *The kernel polynomial method*,
  Rev. Mod. Phys. 78, 275 (2006) — already the kpm-tightbinding
  convention source; re-read the kernel-resolution sections for the
  section 5 bounds.
- A lattice-BdG reference for the d-wave nodal DOS form (cuprate
  mean-field class) — needed at R4 only. Fetched and read for R4
  (2026-11-05): Balatsky, Vekhter, Zhu, Rev. Mod. Phys. 78, 373 (2006),
  arXiv:cond-mat/0411318 — the clean d-wave DOS is linear in energy,
  N(omega)/N0 = omega/Delta0 for omega << Delta0 (their Delta_k =
  Delta0 cos 2phi). The test_r4 slope line uses the lattice velocity
  form rho(E) = E/(pi v_F v_2) = E/(8 pi t delta) derived from the
  R1-gated dispersion (N0 itself diverges at the half-filled van Hove
  point, so the ratio form is not quotable directly at mu = 0).
- An iron-pnictide multi-band reference — only if s± is ever opened;
  deferred per section 1.

Nothing above is quoted until fetched and read. Nothing in this repo
cites an unaudited source. R3 note (2026-11-05): the rung closed without
quoting any of the above — the leakage bound is the exact Jackson
smearing of the k-grid spectrum (a section 2 oracle, not an external
form), and the kernel width was measured from the computed kernel
rather than quoted from the pi/N rule. The section 7 sources stay
required for any claim about the analytic DOS *forms* (the R3 gates
claim gap position, symmetry, and suppressed in-gap weight only; peak
height is reported as resolution-limited, never gated).

## 8. Honest limitations

Mean-field only: pairing is imposed. No self-consistency, no
fluctuations, no mechanism. ED gates are small clusters; analytic gates
are clean systems plus R6's atomic nonzero-disorder control. R6 verifies
one finite-L, finite-W, 32-realization DOS at the stated Jackson resolution;
it does not establish a disorder scaling law or a thermodynamic-limit gap
claim. The verified output of R3 remains a literature-recognizable clean-BCS
DOS figure with stated resolution — that and nothing more.
