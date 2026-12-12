# Lattice packing in three dimensions by sections and tilted layers

**Qian Peng** ([0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and **Peiwei Wu** ([0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

Version 1.0.0, December 12, 2026

## Results

The [manuscript](main.tex) proves that every centrally symmetric convex body in three dimensions admits a lattice packing of density at least $500/(471\sqrt{3})>0.61289$ via a self-contained argument using only the elementary planar bound $\sqrt{3}/2$, and at least $0.621$ when combined with Tammela's classical planar estimate:

$$
\delta(K)\geq\delta_T(K)\geq\delta_L(K)\geq\frac{500}{471\sqrt{3}}>0.61289,
\qquad
\delta_L(K)\geq 0.621\ \text{(with Tammela's planar bound)}.
$$

The proof combines a planar lattice construction, a second-moment comparison for parallel sections, and a weighted great-circle average.

The sharp lower bound $\pi/\sqrt{18}$ holds for symmetric bodies of revolution whose squared radius is concave in squared height, for all three-dimensional $\ell_p$ balls, and for the axial $\ell_p$ balls, including $p=\infty$. Equality in these families and their invertible affine images characterizes ellipsoids. The paper also gives congruent packings of half-bodies, four families of rounded solids, and an obstruction to selecting lattices from finitely many rules with nonsingular limits at the ball.

## Reproduction

Run the [verifier](verify_ulam_3d_packing.py) from the repository root with Python 3.9 or later. It uses only the standard library and works offline. The following commands compare the two outputs byte for byte and print the common SHA-256 digest.

```sh
set -e
out=$(mktemp -d)
python3 -W error -I -B verify_ulam_3d_packing.py > "$out/normal.txt"
python3 -O -W error -I -B verify_ulam_3d_packing.py > "$out/optimized.txt"
cmp "$out/normal.txt" "$out/optimized.txt"
python3 -c 'import hashlib, pathlib, sys; print(hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest())' "$out/normal.txt"
cat "$out/normal.txt"
```

The expected SHA-256 of either output with LF line endings is
`75038e1b88920ded73074fe5833e47c55e4188780b9a5a4f3fd3f70b505347f0`.
Each run starts with `AST 0/0/0/0`, reports `Rejected 31 distinct negative controls.`, and ends with `PASS`.

The verifier checks the rational inequalities and Bernstein signs, volume enclosures, tilt and contact tests, 16 cyclic and 32 staggered bases, octahedral residue test, and example lattices. The geometric and analytic reductions are proved in the manuscript. Appendix A gives the arithmetic specification.

Build the paper with `tectonic main.tex`.

## Citation and licenses

[CITATION.cff](CITATION.cff) gives the preferred citation. The manuscript and documentation are licensed under CC BY 4.0. The verification software is licensed under MIT. See [LICENSE](LICENSE).
