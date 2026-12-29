# Turning fractional routes into real ones, with a better guarantee

**When the standard relaxation of a routing problem ties its stops together well enough, we can turn it into a real route costing at most 48.1% more than the best conceivable one. The classical guarantee is 50%, and the general improvements proved since 2021 are smaller than one part in 10^17.**

Finding the shortest route through many stops is one of the basic hard problems in logistics, chip design and scheduling. A common first step is to solve an easier problem that may use fractions of a leg. Its answer is a floor: no real route can cost less. The difficult step is turning that fractional answer into a real route while keeping a firm limit on the extra cost.

This paper gives a method with a proven limit. The limit depends on something you can compute from the fractional answer: how much connection each group of stops has to the rest, beyond the bare minimum of 2.

| Fractional answer | Real route costs at most |
|---|---|
| Every group of two or more stops, on both sides, has connection at least 3 | **1.4809 ×** the floor |
| All fractions are thirds, with any pattern of bottlenecks | **1.49976 ×** the floor |
| All fractions are quarters, with any pattern of bottlenecks | **1.49999 ×** the floor |

**The obstacle.** Groups with the bare minimum connection are bottlenecks, and they can sit inside one another many layers deep. Earlier general proofs track near-bottlenecks through the whole hierarchy, which is where their tiny constants come from. Here every layer pays its own way, so the guarantee does not weaken with depth.

**What this is.** It is a mathematical worst-case guarantee with a deterministic algorithm that runs in polynomial time. It is not a benchmarked solver, and everyday heuristics often come much closer to the floor on typical inputs.

[Read the paper (PDF)](paper/main.pdf) · [Zenodo DOI 10.5281/zenodo.25736461](https://doi.org/10.5281/zenodo.25736461) · [ORCID](https://orcid.org/0009-0005-1784-7675)

## Precise results

Let `x` be a rational point of the subtour polytope `SEP(n)` and `c` a metric. The point is *δ-gapped* if every cut of value more than 2 has value at least `2 + δ`. It is a *(2+δ)-atom* if every cut with at least two vertices on each side has value at least `2 + δ`. Bounds are factors relative to `c·x`.

| Points | Factor | Theorem |
|---|---|---|
| (2+δ)-atoms, δ ≥ 1 | `1777/1200 < 1.480834` | 1.1 |
| (2+δ)-atoms, δ > 0 | `3/2 − (11/500) · δ/(2(2+δ))` | 1.2 |
| 1/3-integral | `1.49975125` | 1.3(i) |
| 1/4-integral | `1.4999911` | 1.3(ii) |
| δ-gapped, polygon-only cut hierarchy | `3/2 − 0.001085 · δ/(2+δ)` | 1.3(iii) |
| δ-gapped, general | `3/2 − 1.525e-10 · δ/(2+δ)` | 1.3(iv) |

The general bound gives `3/2 − 1.525e-10/(k+1)` for every 1/k-integral point. It exceeds the universal saving `2.786e-18` in Song's preprint ([arXiv:2609.34600](https://arxiv.org/abs/2609.34600)) when δ is above `4e-8`. For half-integral points, the companion monograph below has a much stronger bound.

The paper also proves three limits:

- **Single edges (Theorem 1.4).** The probability that both ends of an edge have even degree in the random tree can tend to 0, so the proofs must average over several edges.
- **Going through halves (Theorem 1.5).** Replacing a fractional point by a half-integral one can cost a factor of at least `14/13`. A black-box reduction to the half-integral case therefore needs a ratio below `39/28` to beat `3/2`.
- **Dual prices (Proposition 1.6).** Under metric costs, laminar optimal vertex potentials are nonnegative when no edge of the optimal point has value 1. This fails without the triangle inequality.

## Check the computations

You need **Python 3.10 or newer** and nothing else. Keep assertions on (do not use `-O`).

```sh
shasum -a 256 -c SHA256SUMS
./verify_all.sh
```

The run takes a few seconds and ends with `ALL VERIFIERS PASSED.` To choose an interpreter, run `PYTHON=/path/to/python3.12 ./verify_all.sh`.

| Program | What it checks |
|---|---|
| `verifiers/verify_atoms.py` | Constants for Theorems 1.1 and 1.2, 220 interval triples, and exact values for the prism family of Theorem 1.4 |
| `verifiers/verify_exact_cuts.py` | Constants for Theorem 1.3, including 10,000 polygon intervals and 1,220 cases of the quarter-integral budget |
| `verifiers/verify_gamma_half.py` | The `14/13` family, a 67-vertex example, and the counterexample for Proposition 1.6 |

All three use exact rational arithmetic. They check the finite computations cited in the proofs, not the proofs themselves.

To rebuild the PDF, run `tectonic main.tex` inside `paper/`.

## Related Papers

- **[half-integral-tsp](https://github.com/jameskurz-personal/half-integral-tsp):** *Half-Integral Points of the Subtour Polytope: Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture.* `hexagon:2612.10617`, Version 2 DOI [10.5281/zenodo.25736459](https://doi.org/10.5281/zenodo.25736459) (Concept DOI [10.5281/zenodo.25729512](https://doi.org/10.5281/zenodo.25729512)).
- **[half-integral-2ecss](https://github.com/jameskurz-personal/half-integral-2ecss):** *Below Three-Halves for Half-Integral Weighted 2-Edge-Connected Spanning Subgraphs.* DOI [10.5281/zenodo.25736458](https://doi.org/10.5281/zenodo.25736458).
- **[uniform-tour-covers](https://github.com/jameskurz-personal/uniform-tour-covers):** *Uniform Tour Covers of Cubic Graphs and Laminar Four-Edge Cuts.* DOI [10.5281/zenodo.25736463](https://doi.org/10.5281/zenodo.25736463).

## About

James Kurz is an independent researcher ([ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675), james.kurz@gmail.com).

AI systems, working under the author's direction, developed and drafted most of the mathematical arguments, wrote the programs and prepared the text. The author chose the problem, decided what to present and takes full responsibility for the content. The arguments were checked by AI systems from different model families. They have not been through human peer review or a proof assistant.

Paper and code are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). To cite this work, see [CITATION.cff](CITATION.cff).
