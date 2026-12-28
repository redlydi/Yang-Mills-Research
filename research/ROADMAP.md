# Research roadmap — 28 December 2026

## Goal

An unconditional solution of the Jaffe–Witten problem. Do not equate any finite-volume lattice estimate or Monte Carlo/Markov generator gap with a physical continuum mass gap.

## Resume from ASTRA-003

Read [CHECKPOINT](../archive/ASTRA-003/CHECKPOINT.md), [NEXT_STEP](../archive/ASTRA-003/NEXT_STEP.md), [LEMMAS](../archive/ASTRA-003/LEMMAS.md), [COUNTEREXAMPLE](../archive/ASTRA-003/COUNTEREXAMPLE.md) and [COMPARISON](../archive/ASTRA-003/COMPARISON.md), then the inherited ASTRA-001 and ASTRA-002 notes. ASTRA-002's complete 33-file archive is not available in the supplied materials. Do not reconstruct missing claims.

1. Audit the archived lemmas, including assumptions, signs, boundary compatibility, and the negative example T3.5. Reproduce the diagnostic scripts independently.
2. Start with the twelve coupled external-link perturbations specified after L3.18 in NEXT_STEP.md, including mixed plaquette Hessian terms and both replicas on the same exterior field. Establish a uniform positive direction and controlled transport if possible, otherwise record a rigorous counterexample to that particular test. This is a local step, not a proof of H3.
3. Prove or replace H3 with a uniform expanded-block estimate D_B(f) <= C n^2 E_{E_{B+}}(f)/lambda, and verify all scaling and boundary conditions. Do not try to prove the isolated-block estimate disproved by T3.5.
4. Independently address H2, the uniform block comparison in the gauge-invariant sector. Account for volume, infrared modes, gauge zero modes and the thermodynamic limit. Verify that H2 is actually sufficient for the required weak-coupling inequality.
5. Check recent existence and conditional mass-gap results from primary sources, matching their exact lattice normalization, limiting measures, group assumptions and physical Hamiltonian. If an existing continuum construction can be used, prove the transfer to that same theory. Otherwise supply the missing construction. Strong-coupling decay alone does not justify the weak-coupling continuum limit.
6. Establish the gap in physical units for all compact simple groups, not just SU(2). Audit nontriviality, spectral support, positive finite lower edge, OS/Wightman reconstruction and dependencies according to the official problem.

## Research discipline

Record precise theorem statements, hypotheses, proofs, counterexamples and unresolved dependencies. Do not treat archive labels as external certification. Distinguish proven, conditional, computational and open results. Use a separate research branch and frequent meaningful commits; update a checkpoint before stopping or losing the environment.

## Reproduce diagnostics

From archive/ASTRA-003/ASTRA_SOURCE_CODE run:
    python3 -B check.py
    python3 -B stationary.py
These are numerical or finite checks, not a continuum proof. The ASTRA-001 Lean file is a local algebraic identity and inequality, not a formalization of Yang–Mills.
