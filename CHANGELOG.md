# Changelog

## 1.0.5 — 2026-11-28 prepared correction (not yet released)

- Section 8, item 1: version 1.0.4 conjectured that the width of the k-query clean class is
  O(N k polylog Q) for every k, and said that a proof would answer the Aaronson–Kuperberg
  question negatively in the clean model. OpenAI's preprint "Polynomial-Time Unitary Synthesis
  from a Boolean Oracle" (5 October 2026) gives polynomial-size circuits with polynomially many
  Boolean queries that restore the workspace within operator-norm error 1/10, which is the
  paper's full-output clean guarantee; if that construction is correct, the conjecture fails,
  and no bound N poly(k, log Q) holds. The item now states the fixed-k question,
  O_k(N polylog Q) for each fixed k >= 3, as open, without a predicted answer.
- Cites Nehoran, Slote and Yuen (arXiv:2609.40351v2): three diagonal-phase queries, or six
  Boolean queries, on O(N log log(N/eps)) oracle qubits suffice for every unitary, with the
  ancillas restored. Both works appeared after version 1.0.4.
- No theorem, proof, number or label of version 1.0.4 changes.

- Release-correction pass: explicitly reduced Boolean circuits to the abstract
  two-selector family and derived the projected error from full-output cleanup.
  Qualified the all-depth conclusion by its clean-model scope; the stronger
  address-uniform doubled-insertion hypothesis for garbage is unchanged.
- Clarified real versus complex operator norms in the transport covariance proof,
  preserving its valid constant. Explained permutation-family tightness versus
  universal capacity and removed duplicated prose and internal shorthand.
- Relabeled stale validation hashes as historical and recorded the corrected
  source/PDF snapshot separately. The release candidate remains unpublished.

- Expanded the AI-use disclosure to match the I3322 disclosure's transparency and
  author-responsibility standard, with Q2-specific verification limits. This is an
  editorial update; the analytic theorem statements are unchanged.

- Fresh-context independent AI audit found no headline proof blocker; this is not
  external peer review. The complete report records scope and residual limitations.
- Repaired the fixed-architecture quantifier in Theorem 7.2 and made its rate's
  target-dimension dependence explicit. No union over architectures is bounded.
- Corrected finite derangement counting and added exact small-case controls;
  displayed table values are unchanged. Floating-point values are not interval certificates.
- Clarified clean compression versus reduced channel, and local-optimizer checks
  versus certification of a torus supremum.
- Prepared publication metadata, manuscript-preferred citation and explicit
  manuscript/code licensing; no DOI or publication is implied by local readiness.

## 1.0.3 — local proof and submission-readiness pass

- Preserved the clean two-query width, address, and matching fixed-error threshold.
- Added the full permutation-transport proof and an exact finite control to the PDF
  appendices; the submission no longer needs a Markdown companion to supply a proof.
- Withdrew the unsupported necessity/minimal-degree interpretation of junk blindness.
  The sufficient conjugation transfer remains; channel duality simplifies its error bound.
- Removed the unproved universal numerical Sudakov constant; finite quadrature was
  not a proof over all packing sizes. The asymptotic conclusions are unchanged.
- Corrected Boolean-table-entry versus address-bit terminology and the scalar
  completely-bounded-forms attribution; added Banerjee and Huang as related work.
- Added exact rational controls, expanded Lean to seven scoped declarations, and
  replaced the all-Mathlib import by targeted imports for bounded reproducibility.
- Added isolated PDF/source-bundle build and source consistency checks.
- Narrowed machine-verification language. No full formalization or external blind
  certification is claimed; see VALIDATION.md.

## 1.0.2 — 2026-09-11

Referee pass on the compiled LaTeX paper (no mathematical defects found). Notation made
one-to-one: capacity constant $`\kappa`$, quantizer levels $`J`$, Section 7 workspace
dimension $`k`$, transport cell map $`\theta`$, labels $`\alpha,\beta`$, coupling $`\Xi`$.
Wording: junk-blindness restricted to linear width arguments; Theorem 6.3 error tolerance;
Corollary 6.5 "below an absolute constant"; Meckes theorem number; repository URL in the
paper. Section 8: any $`N\cdot\mathrm{poly}(k,\log Q)`$ width bound suffices for the
negative answer, and Theorem 7.2 carries it to the garbage model. Markdown and LaTeX
brought into exact agreement (Section 8 consistency checks, citation keys).

## 1.0.1 — 2026-09-11

Fixes from the five-lane refutation-first audit of 1.0.0 (details in `STATUS.md`, "Audit
round of 2026-09-11"). No theorem was found false.

- Proposition 2.2: third term for a contractive $`C`$; verifier now uses contractive $`C`$
  and $`W`$.
- Section 3 rewritten: new Proposition 3.1 (at depth two the final layer cannot change the
  target count); the decisive pair is stated in the three-insertion, one-dimensional-target
  model in which it is verified (Proposition 3.2).
- Corollary 5.2: quantitative packing lemma for $`U(N)`$ with a proof; Proposition 5.3:
  derived Sudakov constant $`C_S\le2.09`$ replacing an unsupported interval.
- Corollary 6.2: correct statement at exponential $`Q`$ (the logarithm is necessary, by
  Theorem 6.4). Theorem 6.3: two different address decompositions allowed. Theorem 6.4:
  repeated-sign-word form, operator-norm error, all symbols defined.
- Section 7: Theorem 7.2 restated in address form with a rate function; Stinespring
  continuity cited as [KSW08] plus [vE23] with the enlargement argument; palindromic form
  noted; Corollary 7.3 scoped to constant error.
- Literature corrections: parallel-query bound attributed to [LMW24]; [DLM26] indexing;
  [Ros26] ancilla count; [AK07] footnote 13; model paragraph of Section 1.2.
- Verifiers: assertions added to the decisive-pair and constant scripts; torus supremum by
  alternating maximisation; end-to-end permutation transport at $`N=1`$; real-linear
  junk-blindness; two-decomposition compression; linter rejects tab bytes.
- Wording: "exactly", "nothing was known", "for every oracle" and similar overclaims
  removed from the abstract, introduction and README.
- LaTeX source `paper/paper.tex` and compiled `paper/paper.pdf` added, with the same
  content and numbering as the markdown.

## 1.0.0 — 2026-09-11

First standalone release.

- Paper: the two-query Gaussian mean width theorem extended from real sign words to
  independent unimodular selectors (Theorem 4.1, constant 2), with the audited real form
  retained (Corollary 4.2, constant 8); corrected unitarity criterion (Proposition 2.2);
  decisive pair (Section 3); capacity and qubit lower bound with the metric erratum
  stated in place (Corollaries 5.1–5.2); the constant requirement (Proposition 5.3);
  tightness at $`Q=\Theta(N^2)`$ (Proposition 6.1, Corollary 6.2); address-length lower
  bound independent of workspace (Theorem 6.3); matching permutation-transport upper bound
  (Theorem 6.4); thresholds (Corollary 6.5); junk-blindness and conjugation transfer for the
  garbage model (Section 7); scope (Section 8).
- Notes: the full permutation-transport construction with all estimates and its
  fixed-encoding converse; the full garbage-to-clean transfer.
- Verification: eight deterministic numpy scripts under `verify/`, run by `run_all.py`.
- Lean: five kernel-checked theorems in `lean/TwoQuery/Q2Width.lean`, built and axiom-checked
  on this date; recorded output in `lean/RECORDED-AXIOMS.txt`.
- Ledger: `STATUS.md` labels every claim as audited, proved here, or not claimed.
