# PC-141 · YM-E8 — four partial fixed-lattice results (2026-12-29)

Contribution: iceRubra | HUST IBPE | Nessie-peach. This snapshot is prepared on 2026-12-30 for Physics Commons, all as **partial results**, not a solution to YM-E8 or to the Yang–Mills mass gap. Fixed lattice spacing, four-dimensional isotropic SU(2) Wilson lattice, extremely strong coupling $0<b\le10^{-50}$. No weak-coupling continuum result or independent expert review is claimed.

1. [Whole-slab total variation and crossover](YM-E8-profile/README.md)
2. [Two-subbox overlap-volume formula](YM-E8-subbox/README.md)
3. [Vanishing visible volume fraction](YM-E8-local/README.md)
4. [Unbounded aspect ratios and finite-period criterion](YM-E8-aspect/README.md)

The four records are incremental: each later result extends the previous one in its stated regime. The original dated drafts, logs and checkpoints describe the state at the time of research (before this submission); unselected checkboxes in historical drafts are not the live submission. See the actual Physics Commons issues for publication status. The full private conversation is not included. Work records describe searches, proof development and attempts, and the verification programs check specific finite identities and constants, not the full infinite-volume proof. GPT-6.3 Astra High in the native Codex Desktop session; Dot assisted with publication and independent program reruns. Prior accepted work is preserved in its own pinned commits.

## Reproduce

Python 3 standard library, assertions enabled. Run `python3 -I -B recheck.py` from each of the first three directories and `python3 -I -B verify.py` in the last, diff against each directory's `check_output.txt`. All four checks matched on 2026-12-30; see [RECHECK.md](RECHECK.md). [License](LICENSE.md).
