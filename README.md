# Chow–Künneth projectors for fourfolds with varying surface and curve factors

Peiwei Wu and Qian Peng · December 30, 2026

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff)

Correspondence goes to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

## Main result

Let $X$ be a smooth projective complex fourfold mapping onto a smooth projective curve $B$ with geometrically integral generic fibre. Theorem 1 assumes that, over an open set after finite base change, a family of surfaces $Y$ times a family of curves $D$ rationally dominates $X$ over the base. The second Higgs map on holomorphic two-forms of $Y$ and the weight-one Higgs map of at least one factor must be injective at a general point. The singular fibres are unrestricted.

For every ample rational divisor class the theorem constructs self-dual absolute Chow–Künneth projectors with rational coefficients. The projected hard Lefschetz maps are isomorphisms of Chow motives. The constructed system satisfies Murre’s (B) in all codimensions and (D) outside codimension two. Filtration independence, (D) in codimension two and multiplicativity remain open here.

Corollary 2 allows two elliptic families and any curve family provided at least one elliptic modulus varies. Proposition 8 gives examples of Kodaira dimension two with unbounded $h^{3,0}$. Section 7.1 identifies a Chow summand whose realization in the numerical example has dimension 344 and Hodge numbers $(15,157,157,15)$.

## Reading the proof

- Sections 2–4 construct the generic inverses and lift them to absolute projectors. Proposition 5 isolates the two restriction conditions used on the total space.
- Sections 5–6 construct divisor-supported lifts of the fixed classes and treat the case of a constant elliptic factor.
- Sections 7–9 give the examples, extensions and limits of the argument.

The threefold pencil construction is developed in [Wu and Peng, *Chow–Künneth projectors on threefolds from holomorphic two-forms*](https://doi.org/10.5281/zenodo.25713528). The [threefold paper in positive characteristic](https://github.com/zxcipo753/murre-chow-kunneth-decomposition-positive-characteristic-threefolds) also treats the product of a complex threefold with a projective line. The present paper gives the additional degree-three argument for a varying fibre product and its rational images.

## Reproduce the finite checks

Use Python 3.8 or newer with assertions enabled. The program uses only the standard library and runs offline.

```sh
python3 -IB -W error verify.py
```

A successful run prints seven passing groups and exits with status zero. The program computes the boundary codimensions in (8), assumes the relations in (8) and their transposes, and checks the algebra of (12) in the two corners. It tests the nine interpolation polynomials conditional on (13) with exponent 19. Inequalities between reduced word dictionaries are diagnostic checks. The remaining tests cover bounded degree calculations, selected tensor and monodromy examples, the two involutions, the discriminants and the numerical Hodge counts. The proofs of the geometric hypotheses, rational equivalences and nilpotence are in the manuscript.

## Build the paper

Run Tectonic from the directory containing the source.

```sh
tectonic main.tex
```

The bibliography is included in the source. Tectonic may download its TeX packages on the first build.
