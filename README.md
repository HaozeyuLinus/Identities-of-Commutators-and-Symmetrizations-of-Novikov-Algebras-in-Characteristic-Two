# Identities of commutators and symmetrizations of Novikov algebras in characteristic two

**Zeyu Hao and Liangyun Chen** · Preprint · 22 pages

[Read the paper (PDF)](Novikov_Commutators_and_Symmetrizations_in_Characteristic_Two.pdf) · [LaTeX source](Novikov_Commutators_and_Symmetrizations_in_Characteristic_Two.tex) · [Verification script](verify_characteristic_two.py) · [Full verification package](Novikov_Characteristic_Two_Verification.zip)

In characteristic two, the commutator and the unnormalized symmetrization of a Novikov algebra agree. The paper determines their common polynomial identities over arbitrary fields of this characteristic, including finite fields.

## Main results

- **Theorem A.** Relative to the Lie axioms, an irredundant basis consists of one multilinear identity in each even degree $n \geq 4$ and one additional identity of degree $2n$ in which each of the same $n$ variables occurs twice.
- **Theorem B.** Modulo consequences of lower degrees, the spaces of new identities are described by exterior powers and their Frobenius twists. The resulting Lie variety has basis rank two and infinite axiomatic rank.
- **Theorem C.** For ordinary differentiation on polynomial and Laurent polynomial rings in one variable, the Lie identities follow from the metabelian identity $[[x,y],[z,w]]=0$. The introduction credits the announcement by Cordeiro and Fideles.

## Reproducing the computations

Run the following commands from the repository root with Python 3.9 or later. Only the standard library is required.

```sh
python3 verify_characteristic_two.py
python3 verify_characteristic_two.py --generate 6
```

The first command compares formal Lie quotients with differential evaluations over the field of two elements in all 66 multidegrees up to relabelling through degree eight. The second prints LaTeX formulas for a multilinear generator of degree six and its associated identity of degree twelve.

The four multidegrees with a new relation through degree eight are listed below. The formal dimension is taken after imposing the Lie axioms and the identities of strictly lower degrees.

| Degree | Multidegree | Formal dimension | Image dimension | New relations |
| ---: | :--- | ---: | ---: | ---: |
| 4 | (1,1,1,1) | 6 | 5 | 1 |
| 6 | (1,1,1,1,1,1) | 50 | 49 | 1 |
| 8 | (1,1,1,1,1,1,1,1) | 603 | 602 | 1 |
| 8 | (2,2,2,2) | 82 | 81 | 1 |

[Expected output](checks.txt) is included for comparison. The [ZIP archive](Novikov_Characteristic_Two_Verification.zip) contains the script, its output, a guide and LaTeX examples for four, six and eight variables. The proofs in the manuscript are independent of these finite checks.

## Building the paper

The bibliography is included in the source. Run the following command three times to resolve the cross-references.

```sh
xelatex Novikov_Commutators_and_Symmetrizations_in_Characteristic_Two.tex
```

The declaration of AI use appears on page 21.

## Companion paper

[Polynomial identities of commutators and symmetrizations of Novikov algebras](https://github.com/HaozeyuLinus/A-Basis-for-the-Lie-Identities-of-Polynomial-Vector-Fields-on-the-Line) treats fields of characteristic different from two.
