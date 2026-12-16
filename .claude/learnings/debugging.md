# Debugging

### Saddle searches slide to trivial saddles from uncrossed-ridge guesses (2026-08-18)
First live hydrolysis TS hunt: the r(Si-Ow) scan ended (1.9 A) with energy
still rising, its endpoint became the Sella guess, and the search relaxed
back to a 208i cm^-1 water-wag saddle — mechanically valid (1 imaginary
mode, IRC converges) but chemically wrong (dG‡ 2.5 vs ~120 kJ/mol lit.).
Diagnosis signature: the saddle's driven coordinate far past the guess and
both quick-IRC ends identical to the reactant complex. Fixes in quarry:
scan_to_maximum (extend until interior max) + escaped-channel guard in
the phase-1 driver. A verified saddle is not necessarily the right saddle.

### CuPy pool fragmentation OOMs multi-hour GPU campaigns (2026-08-19)
First Phase-2 pilot: stage 1 (2 h of geomeTRIC steps on a 66-atom cluster)
ran fine at ~7 GB, then the first stage-2 DF-K gradient died with
cudaErrorMemoryAllocation on the 24 GB card — the CuPy memory pool had
fragmented across thousands of allocations. Fix: free_all_blocks() on the
default + pinned pools at every stage boundary and scan point
(phase2_ladder.trim_gpu_pool). Also: `cmd | tee log` reports tee's exit
code — a crashed driver looks like exit 0 unless `set -o pipefail`.

### GPU4PySCF 1.8.1 DF-UKS Hessian can assert on contiguity (2026-08-19)
Open-shell D2a saddles optimized normally on the GPU, but the analytic
density-fitted UKS Hessian aborted inside `gpu4pyscf.hessian.uks` at
`assert wv.flags.c_contiguous`. Quarry now retries only that failed Hessian on
CPU; geometry, scans, and saddle optimization remain GPU-first. The affected
astro systems contain 3–5 atoms, so this is a bounded tiny-molecule fallback,
not a license to move campaigns onto CPU.

### Composite gradients and meta-GGA Hessians must share one surface (2026-08-24)
The first A2 r2SCAN-3c run attached D4+gCP to SCF energies, but PySCF's
geomeTRIC bridge called `mf.nuc_grad_method()` directly and bypassed quarry's
patched derivative helper. It therefore optimized plain-r2SCAN forces on
composite energies. Patch the derivative factory itself, then independently
check the final composite force. GPU4PySCF 1.8.1's analytic r2SCAN Hessian also
returned 7--11 large imaginary modes for force-converged free-cluster minima;
a central-difference Hessian over the exact full composite gradient returned
zero, as physically required. Never weaken the index gate to accept the fast
Hessian; preserve the failed receipt and use the same-surface gradient fallback.

### Sella 2.5 IRC silently no-ops under ASE 3.29 without an API bridge (2026-08-24)
Sella's `IRC` implements its load-bearing stop rule in `converged()`, including
`first => False` so the mass-weighted kick must happen. ASE 3.29 changed
`Optimizer.irun()` to call `gradient_converged()` directly; the inherited
force-only rule sees the transition state already below `fmax` and returns at
step zero in both directions. Signature: a four-line IRC log containing only
`IRC: 0`, identical forward/reverse coordinates, and a falsely successful
return. Bridge `gradient_converged()` to Sella's `converged()` and regression
assert both directions reject the initial force-only decision.

### Shared-atom FixBondLengths residuals need an independent gate (2026-08-25)
ASE 3.29's `FixBondLengths` can report a converged projected optimization while
three coupled distances sharing atoms still miss their requested values by
`1.2e-4--1.7e-4 A`. Repeated `set_positions()` projection did not monotonically
close the residual in the A2a crest conditioner. Keep an independent final
distance check and fail closed; use a residual-controlled internal-coordinate
conditioner (or a hash-bound previously accepted crest) rather than loosening
the scientific gate.

### Active-subspace Sella can escape a converged local CI-NEB crest (2026-08-25)
On A2a I↔P, a converged seven-image pre-relax/climb and simultaneous internal-
distance conditioner reached `3.95e-6 A`, but unconstrained active-core Sella
then climbed roughly six Hartree in 27 steps before the SCF failed. A finite
single-point failure is not a retry license and the optimizer trajectory is not
a candidate checkpoint. Resume from the hash-bound conditioned crest, constrain
the trust/displacement envelope around the local band tangent, and persist only
a converged saddle; never restart the expensive band or weaken the SCF/index
gates to rescue the runaway search.

### A local trust wall can stop escape without creating a saddle (2026-08-26)
A2a I↔P bounded Cartesian Sella to the exact adjacent climb-image radii: the
physical PES stayed untouched inside `0.344314 A`, a flat-bottom restoring wall
acted beyond it, a hard guard refused pre-PES evaluations past `0.545962 A`,
and Sella's step radius was capped at `0.03 A`. The 300-step run never escaped
(`0.375573 A` maximum; `0.333471 A` final) but settled into a limit cycle near
`0.3--0.6 eV/A`. A trust wall is localization, not evidence of a stationary
point: reject wall-supported/nonconverged geometries and pivot to a bounded
full-system local eigenvector-following or dimer search rather than increasing
the radius, weakening `fmax`, or replaying the same active-subspace attempt.

### Early-TS crests can sit under the scan peak tolerance (2026-08-28)
H+CO's crest at r≈1.9 Å cleared its neighbor by only 2e-5 Ha — under
`scan_to_maximum`'s 5e-5 anti-noise tolerance — so the scan extended into
the product well and raised ScanNoMaximumError despite a genuine interior
maximum 9.6 kJ/mol above the entrance. For flat-approach early TSs, fall
back to the interior *global* maximum (guarded against endpoint maxima and
noise-level rises) and let Sella + the chemical-mode gate be the acceptance.

### Wet-cluster stationary points carry spectator imaginaries <100 cm⁻¹ (2026-08-28)
At production convergence, physisorbed water librations sit numerically
imaginary (observed live: 52.8i beside a healthy 678i TS mode; 76.5i and
32.8i on pre-reactive complexes). Flat noise floors sized for gas-phase
work (30–50 cm⁻¹) fail correct wet structures. Tier the gates: gas strict,
wet sites 100 cm⁻¹ spectator tolerance with the full imaginary list
disclosed in results; keep the ≥200 cm⁻¹ single-chemical-mode gate.

### Pre-optimize hand-built water networks before constrained scans (2026-08-28)
A first *pinned* scan point that also has to settle a seeded water network
walks through strained geometries and can diverge the SCF (DFUKS scanner
death 35 geomeTRIC steps into h-h2co-h2-hco-2w's first point). Relax wet
seeds unconstrained first (checkpointed), then drive the coordinate.

### Treat terminated-complex HF preoptimization as a bounded seed, not a result (2026-09-05)
The first Osa-neutral n=1 ladder attempt passed geometry/collision gates but its
raw crystallographic cluster plus attacker left the B3LYP/def2-SVP DFRKS
convergence basin after one large geomeTRIC move (0.340 A maximum displacement).
The initial gradient improved and constraints stayed within 0.0011 A, then the
next electronic gradient exhausted the existing 150-cycle SCF bound. A required
HF/STO-3G minimum did not solve the class: it exhausted 100 geomeTRIC steps while
energy still descended and the late projected gradient remained 3.6--17x above
the RMS target. Use that finite bounded endpoint only as an explicitly advisory,
hash-bound basin-conditioning seed: restore the frozen shell exactly, verify
identity/collision invariants, qualify one finite converged production gradient,
then leave production optimization and every scientific gate strict. Preserve
failed receipts; never raise SCF limits, weaken convergence, or report HF energy.

### Basin conditioning must preserve proton ownership and failed endpoints (2026-09-05)
Osa-neutral n=1's advisory HF endpoint let production DFT run, but it silently
moved three termination protons to different oxygens. The subsequent strict
production optimization then exhausted 100 steps near—but outside—every
geomeTRIC convergence class, and the strict wrapper discarded its final geometry.
For reactant-basin recovery, gate every hydrogen's unambiguous nearest-oxygen
owner before production, persist a nonconverged production endpoint with exact
input/settings/hash provenance, and allow at most one predeclared continuation
from that endpoint under a fresh optimizer. A finite gradient is an electronic
qualification only; it neither proves the intended proton microstate nor a
minimum.

### Constrained geomeTRIC convergence is not an independent stationary gate (2026-09-06)
A3c's three-owner Osa-neutral n=1 run ended with geomeTRIC 1.1.1 reporting
`Grad_T=1.122e-5/3.712e-5 Eh/Bohr` and convergence, while a fresh gradient on
the canonical frozen-shell-projected endpoint gave component-wise free-atom
RMS/max values of `1.619628e-3/1.229259e-2 Eh/Bohr`. These are different
contracts: geomeTRIC uses its live constrained-run gradient after
`InternalCoordinates.calcGradProj` and reduces per-atom vector norms; the
publication gate independently reevaluates the persisted endpoint, projects
frozen atoms and active bond normals explicitly, then reduces Cartesian
components over free atoms. Preserve both receipts, but let the independent
canonical-endpoint gate decide promotion. Do not infer the calculator-level
cause of a disagreement without a separately authorized calculation.

### Failed SCF fallbacks need per-attempt receipts before another campaign (2026-09-06)
A2b's wB97M-V reactant exhausted both bounded Newton and density-seeded
direct-DIIS routes, but the helper wrote its detailed `attempts` list only on
success. The aggregate terminal receipt truthfully named the failed route while
losing cycle counts, residuals, final-density provenance, and other diagnostics
needed to justify a materially different recovery. Persist a hash/settings-bound
atomic receipt for every attempt, including unconverged exits, and prove the
both-attempts-fail path emits no canonical energy/result/store. Never turn a
missing diagnostic into permission for an identical expensive replay.

### One-shot receipts need observations and independent code checks (2026-09-06)
A reservation or requested optimizer budget alone does not prove an experiment ran: require the first-stage call observation and bind the actual loaded instructions to an independently audited clean revision. Persist energy, gradient and complete frequency returns separately before gates; replay attempts must not replace earlier canonical terminals. Where the optimizer API does not expose iterations or Hessian identity, label requests and source-audit conclusions explicitly rather than fabricating runtime observations.

### A3g cold verification must observe its own process (2026-09-06)
A different worker label does not establish process independence: compare internally observed host/boot/PID/start ticks with the executor reservation and preserve the separate worker-ID requirement. Verification failures and replays belong in unique durable attempt receipts, never in destructive canonical-terminal rewrites; inventory forbidden downstream names recursively on both sides of publication.

### A3g verifier preflight must precede GPU initialization (2026-09-06)
A syntactically valid production candidate previously reached cuTENSOR preload before its verifier identity receipt was parsed or validated. CLI and library verification now share one locked preflight, passing its validated source, runtime, reservation, and stage snapshots into recomputation; CPU-only regressions assert identity rejection and late-stage artifact rejection never initialize the GPU.


### Sella 2.5 `order=1` zero-step convergence on minima under ASE 3.29 (2026-12-12)
Under ASE 3.29, `Optimizer.irun()` checks `gradient_converged()` before step 0, so `Sella(atoms, order=1).run(fmax=...)` returns `True` immediately (`nsteps == 0`) on an already force-converged minimum without ever running `pes.diag()` to check curvature. Saddle wrappers must diagnose projected curvature (`pes.diag(**diagkwargs)` followed by `pes.get_HL_projected(pes.get_Unred()).evals[0] < 0`) whenever initial forces already clear `fmax` or `pes.H.evals is None`.
