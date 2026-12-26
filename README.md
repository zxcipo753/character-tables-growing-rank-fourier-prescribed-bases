# Character Tables in Growing Rank and Fourier Transforms in Prescribed Bases

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 27, 2026

Version 1.1.0 · [Zenodo concept DOI 10.5281/zenodo.25668858](https://doi.org/10.5281/zenodo.25668858) · [Citation](CITATION.cff)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 companion](character-tables-growing-rank-lean4-l113.tar.xz) · [Checksums](SHA256SUMS.txt) · [MIT license](LICENSE)

This version adds a [partial Lean 4 formalization](#lean-4-companion) of finite steps in the proofs. The mathematical results and proofs are unchanged.

## Two transforms

Write $N=|G|$ for the order of the group and $M=k(G)$ for its number of conjugacy classes. The full Fourier transform acts on $N$ coordinates. The ordinary character table acts on $M$ coordinates. The cost is the number of binary complex linear gates in an exact nonuniform circuit, with arbitrary reuse. The bounds below hold for forward and inverse transforms.

## Ordinary character tables

| Group | Table order | Lower bound | Upper bound for each fixed $\epsilon>0$ |
| --- | --- | --- | --- |
| $\mathrm{GL}_n(q)$ | $M\asymp q^n$ | $\Omega(M\sqrt{\log M})$ | $O_\epsilon(M(1+\log M)^{1/2+\epsilon})$ |
| $\det^{-1}(D)/Z$ | $M\asymp q^n/(tz)$ | $\Omega(M\sqrt{\log M})$ | $O_\epsilon(M(1+\log M)^{1/2+\epsilon})$ |
| $S_n$ | $M=p(n)$ | $\Omega(Mn^{1/4})$ | $O_\epsilon(Mn^{5/4+\epsilon})$ |

In the second row $D$ is a subgroup of the multiplicative group of the field, $t$ is its index, and $Z$ is a scalar subgroup of order $z$ contained in the determinant subgroup. The result is uniform as $n$ grows, allowing the field and both subgroups to vary. It covers the special and projective linear groups. Appendix A.2 counts the orbits on the quotient. The first row also holds with bounded dimension as $q$ grows.

Theorem 1 identifies the infimum of admissible logarithmic exponents in the first two rows as $1/2$. The endpoint with no $\epsilon$ loss remains open here. Theorem 2 places the symmetric-table exponent between $1/2$ and $5/2$. Appendix I gives the same powers of $n$ for either parity of the columns and for the alternating table, whose order is asymptotic to $p(n)/2$.

After dividing each column by its Euclidean norm, the first two rows retain the same bounds for every fixed relative Frobenius error below one. This includes simultaneous copies of one normalized table in one direction. Appendix D separates the determinant and scalar conditions using two fixed coordinates of the high-degree torus. The error assertion does not cover the symmetric and alternating tables.

## Prescribed bases for the full transform

Theorem 3 gives $\Omega(N\sqrt{\log N})$ gates in every representation basis of every sufficiently large finite group. Theorem 4 and Appendices G and H address a different quantifier. For $S_n$, $A_n$, $\mathrm{GL}_n(q)$ and the determinant subquotients above as $n$ grows, the following costs hold for a jointly generic prescription and for the worst prescription among unitary bases. The upper bounds use coefficients of modulus at most one and work for every unitary prescription.

| Basis choices | Total cost |
| --- | --- |
| One signal | $N^{\omega/2+o(1)}$ |
| Independent prescriptions for $J$ signals | $J N^{\omega/2+o(1)}$ |
| One prescription shared by $J=N^{\theta+o(1)}$ signals | $J N^{\omega(1,1,1+2\theta)/2-\theta+o(1)}$ |

Here $\omega$ and $\omega(a,b,c)$ are the complex square and rectangular matrix multiplication exponents. The last row holds for fixed finite $\theta\ge0$. With $L$ independent prescriptions, each used on $J$ signals, multiply the last cost by $L$. The lower bounds allow the feedback and joint low-rank and sparse corrections in equation (1). Section G.4 gives explicit unitary changes of basis. The final argument in Appendix H applies the bounds to any family with $k(G)=N^{o(1)}$ admitting a subgroup chain from the identity with largest index $N^{o(1)}$.

For any finite group at any fixed size, the worst exact cost among unitary prescriptions is at most three times the generic cost with unrestricted coefficients. This comparison uses circuit transposition and composition and requires no numerical multiplication exponent.

For each indicated growing family separately, exponent one uniformly over **all prescribed unitary bases** is equivalent to $\omega=2$. This answers the prescribed-basis form of [Umans's second question in Section 6](https://users.cms.caltech.edu/~umans/papers/U19-revised.pdf#page=23). An efficient choice of bases alone has no such implication. The optimal logarithmic costs when the algorithm may choose the bases remain open here.

## Dependencies and scope

[Peng and Wu, *Fourier Transforms and Character Tables of Finite Linear Groups in Fixed Dimension*](https://doi.org/10.5281/zenodo.25667492) treat fixed dimension as the field grows. Sections 5–7 and Appendices A and E of this paper give the growing-rank table arguments.

The logarithmic lower bounds use [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf). The accelerated upper bounds use the abelian algorithm in [The logarithmic exponent of finite Fourier transforms](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf). Appendices C and D address fixed relative Frobenius error below one for identical copies of a unitary full transform or one of the column-normalized tables in Theorem 1. They use [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) and [Gladden's abelian estimates](https://hexagonmath.org/pdf/2612.08182v2). Appendix F gives rigidity and wire bounds.

The reductions to multiplication exponents are independent of their numerical evaluation. Using [the square multiplication preprint, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf) gives the one-signal exponent $9/8$. Using [Vassilevska Williams, Theorem 1 and Corollary 2](https://people.csail.mit.edu/virgi/rectangularmultopt.pdf#page=2) gives the shared-prescription exponent $1+1/(8(1+2\theta))$ per signal. These are external inputs. The prescribed-basis power bounds concern exact targets.

## Lean 4 companion

Section 9 describes the scope of the formalization. The companion proves 87 theorems in ten mathematical modules. An eleventh module imports them all. The results include the short-period bound in (17), a formula for conjugacy classes in a central quotient, and the recovery of $ZY$ from the commutator in Appendix G. For (25), `Interpolation.masked_rank` handles one Vandermonde system. It assumes distinct nodes in each retained column and the prescribed moments for every row and shift in those columns before masking.

Theorems 1–6 and the main appendix theorems remain outside the formalization. In particular, the proofs of the asymptotic circuit bounds still rely on the mathematical arguments and references in the paper.

### Walsh rank in §I.2

The four-term reconstruction in `Cube.completion` works over any field when the retained set $H$ meets every pair of bitwise complements in the same cube. The following three Walsh rank results all require characteristic zero (`[CharZero F]`) in the export. For the full Walsh matrix, `full_rank` gives $\operatorname{rank} W_k=2^k$. For the retained principal submatrix, `principal_rank` and its weighted specialization `low_rank_bound` give only the lower bound

$$
2^k \le 4\operatorname{rank} W_k[H,H].
$$

### Fiber dimensions in §§G.3 and H.2

The entry “G.7–G.8 and H.5” in the archived `verification.json` uses subsection notation for equation numbers. The correct locations are **§G.3, equation (G7) and the dimension part of (G8)**, and **§H.2, the dimension part of (H5)**.

The proofs in `Budget.lean` start with two arrays of fiber dimensions, each with total codimension at most $r$. The lemma `bad_mass` bounds the discarded mass. Under the size assumptions in `SCOPE.md`, `square_budget` and `rectangle_budget` give lower bounds of $H/100$ and $LN/200$ for the respective sums of squared dimensions. In §G.3 the block index already includes the independent copies, so the Lean parameter $J$ is one. In §H.2 it counts the signals sharing each prescription.

The degeneration to individual fibers, the common projections and the multiplication-rank inequalities involving $2s+H+p$ in (G8) and (H5) remain outside Lean.

### Verification record

The [archive](character-tables-growing-rank-lean4-l113.tar.xz) preserves the audited `LEAN_BUNDLE/` directory, including the original manuscript in `reference/main.tex`. Use the [top-level source](main.tex) for the current Section 9. Inside the archive, `SCOPE.md` lists the hypotheses and exclusions by topic, `logs/statements.log` gives the signatures and `logs/axioms.log` records the axioms for each named declaration.

The recorded remote run used Lean 4.35.0 and Mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. All 11 modules built and replayed. Both paranoid checkers accepted the proof export. `nanoda_bin` checked 24,228 declarations with zero errors. This total includes imported dependencies and generated declarations. The only exported axioms are `propext`, `Classical.choice` and `Quot.sound`.

## Reproduce the checks

Verify the package and unpack the companion in a fresh directory containing the eight release files.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf character-tables-growing-rank-lean4-l113.tar.xz
python3 -I -B LEAN_BUNDLE/check_bundle.py
~~~

The last command checks the inventory, the 47 entries in the inner manifest, the recorded results and the SHA-256 of the decompressed proof export. It uses only the Python standard library and does not replay the proofs.

Run the finite checks and build the paper with Python 3.8 or later and Tectonic.

~~~sh
OMP_NUM_THREADS=1 python3 verify.py
tectonic main.tex
~~~

The deterministic verifier uses the Python standard library and requires assertions. A successful run exits with status 0 and ends with “All finite checks passed. Asymptotic estimates and spectral inputs are analytic.” The LaTeX file contains its figure and bibliography.

The symmetric tests run for $3\le n\le11$ with $r=\min(\lfloor\sqrt n\rfloor,\lfloor(n-1)/2\rfloor)$, and for $n\in\{10,11,12,13,18\}$ with $r=2$. The last case includes a four-element cube surviving parity selection. The script also checks finite orbit and quotient calculations, the two fixed torus coordinates at $q=3,4,5$, small character tables, composition of three transforms, feedback derivatives, commutator restrictions, mixed subspaces, exponent substitutions and circuit cuts. These computations are separate from the Lean proofs.
