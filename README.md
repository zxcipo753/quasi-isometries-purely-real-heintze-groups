# Quasi-Isometries of Purely Real Heintze Groups

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Companion computations](verify.py) · [Citation](CITATION.cff)

[Zenodo concept DOI](https://doi.org/10.5281/zenodo.25758367) · [Archived v1.0.1 manuscript](https://doi.org/10.5281/zenodo.25759425)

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

## Stage-1 Lean 4 companion

The companion proves the right-period and left-translation lemmas under explicit chart hypotheses and the lifting lemma under additional geometric hypotheses. The eigenline lemma and the classification are only partially formalized. Nine prerequisites remain in the analytic proof, including the construction of the boundary map and the passage from quotient limits to an equivariant map on the full group. See `SCOPE.md` and `verification.json` inside the archive for the assumptions and `coverage.tsv` for the printed statements.

The separate archive is `Heintze-lean4-stage1-v102.tar.gz`. Its SHA-256 is

```text
2f5fc418d3a6ba4f49ef61cfa27d59a84af454b25757c2a34065987a4a60b00f
```

Place the archive beside `main.tex` and run the following from that directory with Python 3.13 or newer. The Python check verifies the archive before extraction. Use a fresh directory because the archive has no enclosing folder.

```sh
set -eu
python3 -c 'import hashlib, pathlib, sys
p = pathlib.Path("Heintze-lean4-stage1-v102.tar.gz")
if hashlib.sha256(p.read_bytes()).hexdigest() != "2f5fc418d3a6ba4f49ef61cfa27d59a84af454b25757c2a34065987a4a60b00f":
    sys.exit("Archive checksum mismatch")'
mkdir heintze-stage1
python3 -m tarfile --filter data -e Heintze-lean4-stage1-v102.tar.gz heintze-stage1
(cd heintze-stage1 && sh check_bundle.sh ../main.tex)
```

The extraction root contains the library entry point `Heintze.lean`, the modules in `Heintze/`, both archived log directories, the compressed export and the offline checker. The checker accepts the exact v1.0.1 or v1.0.2 TeX source. It compares the saved runs and audits the export with Python. It does not repeat the kernel checks.

## Build and file integrity

Check the supplied files and build the paper with [Tectonic](https://tectonic-typesetting.github.io/) using the same fixed timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1798502400 tectonic -X compile main.tex
```

The manifest covers the PDF, TeX source, Python program, README and citation file. The [Zenodo metadata](.zenodo.json) is maintained separately.

## Citation and license

Qian Peng and Peiwei Wu. *Quasi-Isometries of Purely Real Heintze Groups*. Preprint, December 29, 2026. [Repository](https://github.com/zxcipo753/quasi-isometries-purely-real-heintze-groups).

Released under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/).
