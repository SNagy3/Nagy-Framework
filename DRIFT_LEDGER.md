# Governance, decision and research ledger

See FOUNDATION.md for pinned references and docs/ROADMAP.md for scope.
This combines the drift, progress and decision records. Scheduled-run
counter begins at 0 (earlier scheduled run count cannot be verified from
repository history); increment only for a known scheduled execution.
Every seventh scheduled run: bounded adversarial audit in lieu of
ordinary development. Manual continuations get their own ordinal.

## 2026-12-17 | manual continuation M001 | scheduled counter 0

Parent: 681e19b42631be9a5c257bdfa3e9dcadfcf5d862.
Archive location baseline: f1a7c3f4d073a33394a0c771e2497dbd2f421dcb.
Audit type: pre-change scope/drift review and self-review with independent
direct computation; not an independent human review or a seventh-run audit.

### Drift findings
- L0 objective/architecture: original revised conjecture and log match
  their archived Git blob hashes; existing ROADMAP and detailed alignment
  obligations retained. Recent history includes observed healing through
  small moduli, a rigorous recurrence counterexample, and separate work
  on descent/divergence. README explicitly disclaims a Collatz proof.
- L0 preservation within comparison: the GitHub compare from archive
  location baseline to parent head reported only README, docs, papers,
  src and tests changes, no archive modifications. This does not assert
  branch protection, immutability or complete provenance.
- L2 historical constraint: docs/FIXED_WORD_HEALING.md and
  docs/GENERAL_RECURRENCE.md report m=391 spot checks; existing
  tests/test_infinite_family.py actually iterated m=391. This exceeds
  the user-approved experimental cap regardless of the test's small
  number of states. Stopped affected execution before running the suite,
  removed that case from the active regression, kept original records,
  and added a cap guard in the new representative-cycle routine.
  No permission to expand the cap was assumed. Existing general
  analytical results about unbounded m are not experimental cap changes.
- L2 provenance discrepancy (unresolved, affected work stopped): 12 of
  the 13 current project attachment files have matching blob hashes at
  the parent archive. The project copy of 2-Adic Statistical Approach.pdf
  hashes to 804b03399dbf489f038157b60712221ed1723368; the same-named
  archived PDF has blob efb843922c88600330fb19bb4c357801ab0ed1b9.
  Both are 188846 bytes. The difference's cause/content significance is
  unverified; do not overwrite either or rely on their equivalence.
- Productivity/recursive drift: no unbounded modulus or density search;
  built directly on existing recurrence and closure theorems. No repeated
  precision-loss-only report or duplicate scope document.
- Mathematical residual risk: recent drawdown paper inspected and its
  executable test suite rerun; cited Diophantine estimate and full
  external literature/peer review not verified in this continuation.
  Historical statistical and denominator mistakes are already explicitly
  corrected in docs/CLAIMS.md. No foundational changes proposed.

### Decision, evidence and progress
NF-005/NF-006/NF-009/NF-010: derive exact first mismatch between any
positive integer's valuation sequence and a repeated finite word.
Apply to canonical expanding cycles: h=m+first-wrap cumulative
valuation; complete matches floor((h-1)/T). Prove no divergent positive
orbit has eventually periodic valuations. See docs/PERIODIC_SHADOW.md.
Added arithmetic implementation and tests; did not alter archive or
prior papers. No new dependencies. Direct simulation checks 15,360
small word/start pairs, all 86 historical cycle rotations, and 70
targeted lifts of the two recurring families within m<=300. Full
active suite: 23 tests passed (Python unittest, locally against exact
text snapshot of parent from GitHub; direct Git clone unavailable).
Initial example expectation of 16 matched steps was corrected to 15
after an independently computed direct comparison; rerun passed.

Classification: L2 findings isolated; the above-cap active regression
is corrected, PDF provenance remains unresolved. Unaffected shadowing
research within scope may proceed. No L3 finding established. Review is
self-review supported by arithmetic simulation and GitHub comparison,
not independent scholarly review. No novelty or solution claim.
Next: compare PDF versions without replacing originals; investigate
aperiodic valuation patterns and develop deterministic integer
obstructions rather than increasing canonical graph census. Maintain
separate cycle exclusion and divergence obligations.
