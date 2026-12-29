# Publication metadata

## Title
Explicit Rounding for Metric TSP on Subtour Points with a Cut Gap

## Author
- **Name:** James Kurz
- **Email:** james.kurz@gmail.com
- **ORCID:** 0009-0005-1784-7675
- **Affiliation:** Independent Researcher
- **License:** CC BY 4.0

## Release targets
- **GitHub:** `https://github.com/jameskurz-personal/gapped-subtour-rounding`
- **Zenodo:** DOI [`10.5281/zenodo.25736461`](https://doi.org/10.5281/zenodo.25736461)
- **Hexagon:** submit with Zenodo DOI `10.5281/zenodo.25736461`
- **ORCID:** add one work entry after the DOI is live

## MSC 2020
- `90C27` Combinatorial optimization
- `05C40` Connectivity
- `68W25` Approximation algorithms
- `05C50` Graphs and linear algebra
- `90C57` Polyhedral combinatorics, branch-and-bound, branch-and-cut

## Keywords
Metric TSP, subtour elimination polytope, spanning tree distributions, transfer-current kernel, real-stable polynomials, minimum-cut cactus, derandomization, half-integral domination

## Abstract (plain text)
Let x be a rational point of the subtour elimination polytope such that every cut of value more than 2 has value at least 2 + delta, where delta > 0. For every metric c, we round x in deterministic polynomial time to a traveling salesperson tour whose cost is at most an explicit factor below 3/2 times c*x. The proofs are direct. They use neither the hierarchical payment theorem of Karlin, Klein, and Oveis Gharan nor any bound on how deeply the minimum cuts nest.

If x has no proper minimum cuts, the factor is 1777/1200 < 1.480834 when delta >= 1 and 3/2 - (11/500) * delta/(2(2+delta)) for every delta > 0, for arbitrary denominators and any number of vertices. The first bound biases a random spanning tree toward a matching. The second combines a projection inequality on vertex stars with a minimum-spanning-tree fallback.

If x has proper minimum cuts, nested to any depth, the factor is 1.49975125 for 1/3-integral points, 1.4999911 for 1/4-integral points, 3/2 - 0.001085 * delta/(2+delta) when the minimum-cut hierarchy consists of polygons, and 3/2 - 1.525e-10 * delta/(2+delta) in general. The last bound saves 1.525e-10/(k+1) on every 1/k-integral point with k >= 2.

We also prove three limits. A single edge can have both endpoints even with probability tending to 0, even at points of full support. Replacing a fractional point by a half-integral one can cost a factor of at least 14/13, so a black-box reduction to half-integral TSP needs a half-integral ratio below 39/28 to beat 3/2. Finally, for metric costs, the vertex potentials of a laminar optimal dual are nonnegative when the optimal point has no edge of value 1; this fails without the triangle inequality. Short Python programs in exact arithmetic check the finite computations.

## Plain-English summary
Finding the shortest route through many stops is hard, so solvers often start from an easier problem whose answer is a lower bound on every route. That answer can use fractions of a leg, and it has to be turned into a real route. This paper bounds how much that step can cost.

The bound depends on how strongly the fractional answer ties each group of stops to the rest. If every group of two or more stops, on both sides, is tied to the rest with total weight at least 3, the route costs at most 1.4809 times the lower bound. If some groups are tied with the minimum possible weight of 2, and such groups sit inside one another to any depth, the method still beats 1.5: by 0.00024875 when all fractions are thirds, by 0.0000089 when they are quarters, and by a very small explicit amount whenever there is a gap above 2.

The paper also shows where the approach stops. Some single legs carry no usable parity information, rounding to halves first can cost at least 7.69 percent, and the dual prices attached to stops are never negative when distances obey the triangle inequality and no leg is fully used.

These are worst-case guarantees, not running-time or benchmark results.

## Companion work
- James Kurz, *Half-Integral Points of the Subtour Polytope: Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture*, `hexagon:2612.10617`, Version 2 DOI [`10.5281/zenodo.25736459`](https://doi.org/10.5281/zenodo.25736459) (Concept DOI `10.5281/zenodo.25729512`, repository [`half-integral-tsp`](https://github.com/jameskurz-personal/half-integral-tsp)).
- James Kurz, *Below Three-Halves for Half-Integral Weighted 2-Edge-Connected Spanning Subgraphs*, DOI [`10.5281/zenodo.25736458`](https://doi.org/10.5281/zenodo.25736458) (repository [`half-integral-2ecss`](https://github.com/jameskurz-personal/half-integral-2ecss)).
- James Kurz, *Uniform Tour Covers of Cubic Graphs and Laminar Four-Edge Cuts*, DOI [`10.5281/zenodo.25736463`](https://doi.org/10.5281/zenodo.25736463) (repository [`uniform-tour-covers`](https://github.com/jameskurz-personal/uniform-tour-covers)).
