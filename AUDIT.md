# Audit of the original manuscript

**Original:** *An explicit primitive Bloch class for the cubic field of discriminant −44*, by Sumit Kumar Jha, 20 pages (`original/zagier44_primitive_bloch.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 18 pages).
**Checks:** `verification/`. There are 128 automated checks and all pass; run `python3 verification/run_all.py`.

The paper has two kinds of content:

1. **Finite, explicit computations.** Integral Bloch identities, specialization characters, the triangulation and holonomy certificate, zeta values, permutation-module determinants, square classes, F₇ arithmetic, and rational bounds. **All of these were recomputed independently, and every one is correct.**
2. **Imported theorems.** Burns–de Jeu–Gangl–Rahm–Yasaki, Johnson-Leung–Kings, Johnson-Leung, Oukhaba–Viguié, Levine, Burns–Flach, Hutchinson, and Vezzosi–Vistoli. Their use was read line by line for logical consistency. Where the sources were accessible, their hypotheses were compared with the way they are applied (Section C). The scripts cannot check these theorems.

**No error was found.** One numerical slip in my own first transcription of Appendix C turned out to be a misreading of the extracted text; the original is correct.

## A. Independent confirmations (see `verification/`)

* **Field data:** f = x³ − x² − x − 1 is irreducible with discriminant −44, O_K = Z[t], h(K) = 1, and the root locations are as claimed.
* **Identities (7):** all six relations hold exactly in K.
* **Prop. 2.1:** in the symmetric tensor quotient, computed exactly on the S-unit subgroup ⟨−1, t, v⟩, δ_S[b] = −4 t⊙v and δ_S[c] = t⊙t + 4 t⊙v. Hence δ_S γ = t⊙t and δ_S β = 0. The 7-adic character sends t⊙t to 1. Under D, the five-term relation at (b, bc) and the identity [t²] = 2[t] + 2[−t] − 3C_K are consistent.
* **(31):** 4(1−t)⊗t + (1−s)⊗s = 0 holds in K^×⊗K^× (full tensor).
* **Appendix A:** all five weight rows satisfy the inverse, complement and five-term identities exhaustively. The residues t̄ are simple roots, and h(β) = 2, 1, 3, 2, 3 as tabulated. The parity identity (17) holds at q = 7.
* **Appendix B, checked exactly in L = Q[r]/(P(r)):**
  * t = (1 − 2c)⁻¹ satisfies the cubic, and r(1 − r) = (1 − c)².
  * The trace triple (12) holds, and the commutator-trace condition gives −16t² + 24t + 8.
  * Both identities (13) and both filled relators hold in PGL₂(L).
  * All six tetrahedra have the stated shapes.
  * All 24 face pairings agree with the encoding (35), with A = M₁⁻¹ and B = M₃⁻¹M₁².
  * All seven edge and filling equations hold.
  * Numerically, the dilogarithm sum of the shapes equals V = 3.17729327860…
* **Prop. 3.1:** the Euler product of ζ_K(2) to 3·10⁶ equals 4π⁴V/(3·44^{3/2}) to relative error 2·10⁻⁸. The functional-equation constant 44^{3/2}/(16π⁵) holds, as do ζ′_K(−1) = V/(12π) and L′_E(−1, χ) = −V/π. The Jones–Reid volume equals V.
* **Lemma 5.1 and Section 6 arithmetic:**
  * Splitting in K is as predicted by Q(√−11) and x² + 11y², checked for p < 5300.
  * 2 is inert in E and Cl_E((2)) ≅ C₃.
  * 3 and 5 split, 7 and 13 are inert, and 11 ramifies.
  * |Δ| = 15(p² − 1) or 15(p − 1)², which is prime to p for p ≥ 13, and |Δ| = 720 for p = 7.
* **Lemma 5.2:** the determinants −54, −2 and 9 hold, and ρ is a representation of S₃.
* **Prop. 7.3:** 2 = t²(t−1)³ and N(t−1) = 2. At (7, t−3), 2 is a square and t is not. In H, −w = 1 + (w−1)², and −1 is not a sum of two squares in Q₂.
* **Prop. 7.6:** the reductions w ≡ w⁴ ≡ 4, t ≡ 3 and s ≡ 4 hold; the cup constants are 4, of order 3; (1 − 3)⁶ = (1 − 4)³ = 1. In Z/48, 3r_K = 2μ + ν and 3r_H = 15ν force r_K ≡ ν ≡ r_H (mod 2).
* **Lemma 7.5 and Appendix C:** J = 3.0000000 numerically. The rational bounds with N = M = L = P = 16 give 6.0461 ≤ D(θ)/√7 ≤ 6.0489 and 1.0928 ≤ L(2, χ₋₇) ≤ 1.2178, hence 2.837 ≤ J ≤ 3.163.
* **Belabas–Gangl correction:** X³ + 2X² + 2X + 2 has discriminant −44, and t³g(−1 − 1/t) = f(t).

## B. Presentation issues fixed

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| B1 | Throughout | Heavy symbol reuse (see table below), e.g. *K* for the field and for K-groups' indices, *F* for a generic field, a matrix *A³B²*, and a ray class field; *A* for a matrix and for K₃(O)/tors; *M* for the Galois closure and for pairing maps; *G* for S₃, an Iwasawa group and a relative K-group; *J* and *j* for two different indices. | Each object has its own symbol. |
| B2 | Intro | The statement of results was interleaved with definitions; jargon such as "primitive", "indecomposable quotient", "pre-Bloch group" appeared before being explained. | Notation, Bloch groups and results are now separate subsections. Each term is defined in words first. A one-paragraph method overview explains the two arithmetic parts. |
| B3 | Prop. 2.1 proof | The vanishing of 4 t⊙t and of terms with −1 in T(K) was used silently. | Stated: x⊙x and (−1)⊙x have order dividing 2. |
| B4 | Prop. 3.1 | "Hopfian" was used without definition. | Defined: every surjective endomorphism is injective. |
| B5 | Section 4 | The role of the weight identities was described only in the appendix. | They are stated as (4.3) in the main text, with the sentence that they define a homomorphism on QP(F_q). |
| B6 | Section 6 | The descent theorem of Johnson-Leung was cited without saying that it is conditional on the main conjecture. The paper's own split-prime restriction comes from that input. | Now said explicitly (see C2). |
| B7 | Section 7, Prop 7.6 | The letter ι names the inclusion K₃(F₇) → G, while the residue map has no name; this was ambiguous in the original display. | The exact sequence is written with ι as the inclusion and the residue map described in words. |
| B8 | Corollary 1.2 proof | The final index-two statement was left implicit. | Stated: B_S(K)_tf = Z β̄ = Z·2γ̄. |
| B9 | Theorem 1.1 | The numerical value of V was not given. | Added: V = 3.1772932786…, the volume of 𝒩. |

Notation changes:

| Object | Original | Rewrite |
|---|---|---|
| pre-Bloch group | P(F) | 𝒫(F) |
| degree-6 polynomial | P(r) | P₆(r) |
| entries of B | p(r), q(r), s(r) | p₁, p₂, p₃ |
| K₃(O_H)/tors | A(H) | Λ(H) |
| manifold | N | 𝒩 |
| shape 1/(1−c) | a | ĉ |
| holonomy words | F = A³B², W | Φ₁, Φ₂ |
| pairing maps | M₁, …, M₅ | g₁, …, g₅ |
| vertex coordinates | u, v, w | u, u′, u″ |
| S₃ generators and subgroups | a, b, H₃, H₂ | σ, τ, G₃, G₂ |
| Iwasawa group | G, Γ | 𝒢, Γ_p |
| ray class field mod 𝔣 | F | E_𝔣 |
| relative group over F₇ | G | 𝒦 |
| rational functions in relative classes | g_x, h_K, h_H | λ_x, λ_K, λ_H |
| auxiliary index | J | J_H |
| set of dyadic primes | S | Σ₂ |
| residue field | k | κ |

## C. Reliance on cited results

| # | Reference | Status |
|---|-----------|--------|
| C1 | Johnson-Leung–Kings (arXiv:0804.2828) | The abstract confirms the paper proves the main conjecture for imaginary quadratic fields for all primes p, and deduces the equivariant version when a μ-invariant vanishes. The manuscript uses the characterwise version, plus an integral character decomposition when p ∤ \|Δ\| (p ≥ 13 and p = 7, 11), and μ-vanishing via Oukhaba–Viguié at p = 3. This matches. |
| C2 | Johnson-Leung (arXiv:1307.2607), Theorem 4.3 | Checked: Theorem 4.3 states that the Iwasawa main conjecture implies the local equivariant Tamagawa number conjecture at j < 0 for every prime p ≠ 2. The split and p ∤ 6 hypotheses of her main theorem come from the source of the main conjecture (Gillard). The manuscript's use at inert, ramified and p = 3 primes, after supplying the main conjecture itself, is therefore consistent. **Note:** that paper is internally inconsistent in its wording (the abstract says p ≠ 2, 3, the main theorem p ∤ 6, Theorem 4.3 p ≠ 2), and its Lemma 3.5 uses an auxiliary ideal prime to 6. It is worth confirming against the published version that nothing in the descent excludes p = 3. |
| C3 | Burns–Flach, §3.4 Lemma 5 (lattice independence at p = 3) | Not checked against the source. |
| C4 | Burns–de Jeu–Gangl–Rahm–Yasaki (Prop. 3.27, Thms 3.4/3.23/3.25, Cor. 2.6, Conj. 3.33) | Not checked against the source. The numbers derived from them (torsion of order 6, R₂(H) = 6\|ζ′_H(−1)\|, J = 3) are consistent with the independent computations above. |
| C5 | Hutchinson Thm 4.9, Levine Thms 4.5/4.12, Vezzosi–Vistoli Thm 2.1, Oukhaba–Viguié Thm 1.2, Neumann–Yang Thm 8.5, Jones–Reid Table 1 | Not checked against the sources. The Jones–Reid volume formula and trace triple are consistent with the independent computations. |

## D. Author information

Full postal address and e-mail, and an author-contributions statement, added. The original competing-interests and data-availability statements are kept, with the repository link.
