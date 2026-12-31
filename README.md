# Forsythe’s 1954 question on polygonal membranes

**Letian Cheng · Research draft · 31 December 2026**

[Read the six-page proof](output/pdf/paper.pdf) · [TeX source](paper.tex) · [Proof checks](AUDIT.md) · [Literature search](LITERATURE.md) · [Verification code](verify.py)

A stretched membrane is fixed along its edge. A square grid replaces it with a network of points. Does that network always underestimate the lowest vibration frequency, even when the grid is coarse?

[George E. Forsythe, p. 470](https://msp.org/pjm/1954/4-3/pjm-v4-n3-p08-p.pdf#page=5) asked this for convex polygons assembled from grid squares and triangular half-squares. His proof covered sufficiently fine grids. This draft proposes a proof at every admissible spacing with an interior grid point.

## A sharp correction

Write $\lambda$ for the first Dirichlet eigenvalue and $\lambda_h$ for its ordinary five-point approximation at spacing $h$. These quantities are squared frequencies in the normalization of the paper.

$$
\lambda_h < \frac{2}{h^2}\arccos^2\!\left(1-\frac{h^2\lambda_h}{4}\right)\le \lambda .
$$

The correction recovers the exact answer on every grid-aligned square. These are the only equality cases.

The key step is entirely discrete. For the spectral radius $\rho_h=4-h^2\lambda_h$ of the interior adjacency matrix, we prove

$$
\rho_{h/2}^2 \le 8+2\rho_h .
$$

Squaring the adjacency matrix on the fine grid turns the problem into counting paths between old grid points and cell centres. A diagonal side can cut off a path. The same side also removes a centre, which restores the matrix bound. One application of the comparison already detects equality.

## Reproduce

Run the following commands in the repository root.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=output/pdf paper.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=output/pdf paper.tex
python verify.py
python verify.py --spectra
```

Use Python 3.10 or newer with assertions enabled. Only the last command needs NumPy. The figures are drawn in TikZ.

The analytic proof stands on its own. The exact local tests and small numerical examples are supplementary. This is an AI-assisted proof proposal awaiting independent review. The search documents the sources checked and does not establish priority.
