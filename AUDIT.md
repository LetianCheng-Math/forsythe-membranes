# Proof audit

The questions below are the main failure modes checked while preparing the draft. This is an internal review.

## What is being compared?

The side directions are horizontal, vertical or diagonal with slope $1$ or $-1$. At unit spacing the sides have integer offsets when their normals have coordinates in $\{0,1,-1\}$. Every such inequality has slack at least one at an old interior vertex. This explains the diagonal 4 in the five-point matrix even when a vertex has no interior neighbours. The first eigenvalue exists on the discrete side only if there is at least one interior grid point.

At a retained cell centre, the slack is at least $1/2$ for an axial normal and one for a diagonal normal. Hence the complete closed cell is inside the closed polygon. The two different slack bounds are essential at a clipped corner.

## Two steps on the fine graph

The fine graph is bipartite. In its squared adjacency matrix, the old vertices and the centres form one block. Its top eigenvalue equals the square of the full spectral radius, including when the graph is disconnected. For an incident old vertex and centre both paths survive because moving half an axial step from the old vertex stays inside. A centre can lose some of its return paths. This explains the diagonal subtraction in $E$.

The entrywise comparison $BD\ge DE$ does not by itself exclude a nonnegative top eigenvector in the kernel of $D$. Such a vector can only use centres whose cells have no interior corners. An adjacent retained cell would trap the polygon in a strip one grid unit wide between consecutive grid lines. The old grid would then be empty. Thus the corresponding rows of $E$ have no off-diagonal entries and the remaining eigenvalue is at most four.

## The two matrix orders

The comparison for $BD$ is entrywise. The estimate for $DD^{\mathsf T}$ is a quadratic form inequality. For the latter it matters that $XY$ and $YX$ are counted separately near a diagonal side. At a diagonal neighbour each missing intermediate vertex contributes $1/2$ to the absolute off-diagonal row sum. Its supporting side removes one centre in the same row. A centre can be used by two ordered paths, so the total charge is at most one. Formula (6) keeps both the unused part of that charge and the squared differences.

## Sharpness

Equality at one step gives a nonnegative top vector of $DD^{\mathsf T}$ that is also a top vector of $B$. This uses $B\succeq0$, which follows from the axial adjacency norm bound. A missing centre at a lowest positive vertex either gives a strictly positive diagonal excess or forces a positive vertex below it. Each of these alternatives contradicts equality. The same reasoning applies at the top. The first eigenvector of every active horizontal or vertical path has full support and determines its length. This step includes the one-vertex path and requires no global connectivity assumption.

## Which limit is needed?

The smooth test-function calculation gives $\limsup\lambda_{h/2^j}\le\lambda$. This direction suffices because the corrected quantities are nondecreasing and differ from the raw ones by a factor tending to one. No convergence theorem about finite-element eigenfunctions at polygon corners is needed.

## Independent implementations of the finite checks

[Recorded results](literature/verify.log) come from [verify.py](verify.py).

* **Integer arithmetic.** Anchor an old vertex at zero. In units of half a coarse step every tested dot product is at most four. A supporting inequality with integer slack at least three has the same local effect as an absent side. Each of the eight directions therefore has three states. The code checks all $3^8=6,561$ configurations, including redundant sides. It computes the two products in the entrywise comparison, the row excess and the signs of the endpoints in a saturated row.
* **Floating point.** A separate routine constructs the two adjacency matrices directly from grid vertices for 1,490 admissible polygons with bounding rectangles of integer sides from two to five. It extracts the blocks by squaring the fine adjacency matrix. Only the four grid-aligned squares give equality within the specified tolerance. These small tests would miss errors confined to larger graphs.
* **Scope.** The script does not formalize the proof in a theorem prover. In particular the variational passage, the Perron argument and the geometric equality classification are mathematical deductions in the paper.
