# Quasi-Isometries of Purely Real Heintze Groups

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Companion computations](verify.py) · [Citation](CITATION.cff)

## Main result

Let $N_i$ be simply connected nilpotent real Lie groups and let $D_i$ be derivations of their Lie algebras with strictly positive real eigenvalues. For arbitrary left-invariant Riemannian metrics, the groups

$$
G_i=N_i\rtimes_{\exp(tD_i)}\mathbb R
$$

are quasi-isometric if and only if they are isomorphic as Lie groups. Equivalently, there are a Lie algebra isomorphism $A\colon\mathfrak n_1\to\mathfrak n_2$ and a positive constant $c$ such that $AD_1=cD_2A$. When both nilpotent groups are nontrivial, $c$ is the ratio of the least eigenvalue of $D_1$ to that of $D_2$.

This is the classification in [Cornulier’s Conjectures 19.4 and 19.88](https://doi.org/10.1017/9781108332675.020).

## Reading the proof

Sections 1–3 construct a bilipschitz boundary map at a point of positive volume density. Sections 4–5 turn an exact increment along one eigenline into equivariance under its normal closure. Sections 6–8 lift quotient symmetries by averaging and complete the induction. Each step keeps the action on the previously identified subgroup.

Sections 9–10 illustrate why the same linear map must respect the Lie bracket and the derivation. Two 19-dimensional nilpotent algebras carry identical derivation matrices, yet the determinants of their bracket pencils have disjoint cross-ratio orbits. A step-six example shows how conjugation enters the averaging formula.

## Reproduce the computations

Run the following from the repository root with Python 3.8 or later. The script uses only the standard library.

```sh
python3 -B verify.py
```

| Model | What the program checks |
| --- | --- |
| Jordan blocks and heights | Two kernel filtrations, a rational change of basis, unipotent exponentials and logarithms, and six heights with time factor $3/2$. Omitting the factor fails the comparison. |
| Bracket pencils | 192 basis commutators give three degree-eight determinants. The program evaluates each at nine finite parameters and at infinity, checks all 24 orderings for each cross-ratio orbit, and verifies a change of basis on all 64 mixed basis pairs. |
| Singular shear | 384 paired comparisons at the singular slice, with both signs of the increment and samples with nonzero central error. |
| Step-six group | 49 endpoint pairs with four translates, both fiber identities on sample generators, adjoint transport, finite averages and three conjugations of shrinking inputs. |

The checks use exact integer and rational arithmetic. The degree bound makes the determinant comparisons polynomial identities for the three pencils, and the basis comparisons extend by bilinearity. The remaining sampled identities provide finite tests. The analytic proof of tracking, measure differentiation, convergence of rescalings, the right-period lemma and limiting averaging is in the paper. The program does not formally verify the theorem.

## Build and file integrity

Build the paper with [Tectonic](https://tectonic-typesetting.github.io/). Check the supplied files against the manifest before rebuilding, since a new PDF may contain a different creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
```

The manifest covers the supplied PDF, TeX source, Python program, README and citation file. The repository also includes [Zenodo metadata](.zenodo.json).

## Citation and license

Qian Peng and Peiwei Wu. *Quasi-Isometries of Purely Real Heintze Groups*. Preprint, December 29, 2026. [Repository](https://github.com/zxcipo753/quasi-isometries-purely-real-heintze-groups).

Released under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/).
