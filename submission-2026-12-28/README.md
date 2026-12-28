# PC-141 / YM-E8: finite-lattice response, reflection, and estimator risk

**Contribution:** Partial results and obstructions for the periodic-to-vacuum comparison in the Yang–Mills existence and mass gap problem. These are finite-lattice or explicitly conditional results, not a solution of YM-E8, YM-D15 or the physical four-dimensional continuum mass gap. No official problem checker exists; local replay is not expert peer review.

This follow-up extends [#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) and the other earlier accepted partial submissions [#9182](https://github.com/OpenRSI-Foundation/physics-commons/issues/9182), [#10348](https://github.com/OpenRSI-Foundation/physics-commons/issues/10348), [#10349](https://github.com/OpenRSI-Foundation/physics-commons/issues/10349), [#10350](https://github.com/OpenRSI-Foundation/physics-commons/issues/10350). Their pinned versions are unchanged. Earlier submissions are AI-checked, not expert-reviewed.

## A. Periodic trace and finite reflection data

- [Response](YM-E8-response/README.md): for a positive transfer and time-face coupling path under the stated hypotheses, an integrated mirror covariance controls the angle arctan(sqrt(Z_q−1)); a small endpoint covariance alone does not suffice. Anisotropic counterexamples distinguish a full distribution of individual plaquette traces from large Wilson-loop tests.
- [Reflection](YM-E8-reflection/README.md): same-period symmetric readout matrices and the finite-data limitation on eliminating unequal-energy contributions; three exact readings improve the half-period upper bound for the specified isotropic SU(2) observable. Abstract positive-measure lower bounds are not physical spectral gap results.

## B. Cost of measuring the coupling response

The target is the derivative of a stationary mirror-slice covariance in a finite four-dimensional isotropic SU(2) Wilson periodic lattice. The term “time” in the Markov-record analysis denotes **sampling time**, not physical propagation time. Related work on multilevel conditional averaging is established (Lüscher–Weisz, [hep-lat/0108014](https://arxiv.org/abs/hep-lat/0108014)); the distinct question is the matched-budget centering strategy including initialization, drift, shared-center correlations and record discreteness.

| Regime | Conclusion under the exact assumptions in the proof | Evidence |
| --- | --- | --- |
| Direct vs conditional response | Third connected response controls spatial scaling; conditional split retains the cut-distribution derivative and conditional fluctuation terms | [cumulant](YM-E8-cumulant/README.md), [slab](YM-E8-slab/README.md) |
| Shared center and independent complete trajectories | Exact comparison of averaged roles, including temporal covariance and cost; preparation cost can reverse the ranking | [shared](YM-E8-shared/README.md), [trajectory](YM-E8-trajectory/README.md) |
| Fixed Haar preparation, volume-dependent coupling | Ratio at most 0.96 for the stated budget, all positive integer record lengths; coupling interval depends on volume | [start](YM-E8-start/README.md) |
| Exact stationary preparation | y ≤ 2×10⁻⁵, ratio ≤ 0.92 at stated expected budget; all-candidate cost ratio ≤ 0.97, not a deterministic runtime bound; fixed preparation has a counterexample | [volume](YM-E8-volume/README.md) |
| Haar preparation and fixed switch rule | y ≤ 10⁻²⁴, stated exact budget, same prescribed switch rule; 0.92 upper bound, limitations for independently chosen switch times | [switch](YM-E8-switch/README.md) |
| Haar preparation, separately optimized switch and common record length | y ≤ 10⁻²⁴, budget 4N(1+4k) for every k≥1: four-trajectory MSE ≤ 0.86 times optimal three-trajectory MSE, with the specified estimator class. Arbitrary budget WN, W≥20: bound 0.98 outside [27,36), [51,52), [63,68), [99,100); all four exception intervals admit an analytic finite-lattice reversal. | [optimal](YM-E8-optimal/README.md) ([Theorem 4](YM-E8-optimal/comparison.md), [Theorem 5](YM-E8-optimal/budget.md)) |

The final comparison requires time extent 2m≥8, each spatial extent ≥4, N=8mV links, independent Haar initialization, 4N random single-link heat-bath updates before the first record and between records, one mirror-slice reading per side at least one step from the cut, fixed common length within each method, averaging all distinct roles, and preselected rather than data-dependent switch times. A large lattice in the exception construction is analytic, **not simulated at that size**. Budgets count Haar preparation and updates or candidate pairs, not wall-clock time. These small coupling windows do not establish weak-coupling continuum behavior or the generation of nonzero renormalized physical observables.

## Evidence and reproducibility

- [Original selected time-stamped research ledger](ledger.md), per-stage README, checkpoint, exact proof formulas and original verification scripts/output. Historical drafts are labeled and superseded by final proofs.
- [Independent replay](RECHECK.md), run by the coordinating assistant after the native Codex research session finished, includes all 35 programs. This tests specific algebraic identities and finite examples, not every general proof step.
- [License](LICENSE.md): original text/data CC BY 4.0; original code Apache-2.0. External sources retain their own licenses.
- No full public AI trajectory is claimed. The retained ledger and checkpoints record the discovery chronology, including failed routes, not just a verification replay. The full source sessions are kept privately. Submission is a partial result, not a grade A claim.
