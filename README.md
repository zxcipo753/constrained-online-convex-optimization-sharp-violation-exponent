# The Sharp Violation Exponent in Constrained Online Convex Optimization

Qian Peng and Peiwei Wu  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[First release, December 28, 2026](https://doi.org/10.5281/zenodo.25747879) · [GitHub release](https://github.com/zxcipo753/constrained-online-convex-optimization-sharp-violation-exponent/releases/tag/v1.0.0)

**The expanded manuscript is [main.tex](main.tex).** The first release established the sharp violation exponent for a regret budget of $C\sqrt{T\log T}$ with $C\ge4d+7$. The [archival PDF](main.pdf) is the unchanged first release. It predates the extensions below. A new PDF has yet to be built from the expanded source.

## Results in the expanded source

For each fixed dimension $d\ge2$ and fixed $C>1$, the minimax cumulative positive violation under a worst-case static regret budget of $C\sqrt T$ is

$$
\mathcal V_d(T,C\sqrt T)=\Theta_d\!\left((\log T)^{(d-1)/(d+1)}\right).
$$

The second argument of $\mathcal V_d$ denotes the absolute regret budget. The threshold in $T$ can depend on $C$. The constants in the violation rate depend only on $d$.

A deterministic learner knows the horizon and plays in the Euclidean unit ball. After seeing the action, the adversary reveals a convex 1-Lipschitz loss and a convex 1-Lipschitz constraint. The comparator is the best fixed point satisfying all constraints. The feasible set can be a singleton. Violation is the sum of the positive parts, taken separately on each round.

- The policy guarantees regret at most $\sqrt T+O_d((\log T)/\sqrt T)$. Its feedback consists of one loss subgradient and one constraint value per round, plus a constraint subgradient on rounds above tolerance.
- For known fixed $0<\mu<1$ and $\mu$-strongly convex losses, the same violation exponent holds at budget $C\log T$ for fixed $C>1/(2\mu)$.
- At the exact minimum budget $\sqrt T$, every eligible policy incurs worst-case violation $\Omega_d(T^{(d-3)/(2(d-2))})$ for $d\ge4$. The exact-budget rate is undetermined.

Section 2 gives the ordered lower construction. Sections 3–5 prove the upper bounds using a weighted mean, a reciprocal integral and the volume of spherical caps. Section 6 replaces exact integration with a deterministic grid using $T^{O(d^2)}$ real operations overall, with square roots and exact oracle replies. This is a theoretical cost bound for fixed dimension. It does not bound bit complexity. Section 7 proves the separation at the exact budget.

## Reproducibility

Run these commands from the directory containing the files. Python 3.9 or newer suffices. The verifier uses only the standard library and requires no external data.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The full local manifest includes the hidden file `.zenodo.json`. Its PDF entry authenticates the archival PDF. Matching file digests alone cannot establish agreement between a PDF and a revised source.

The script checks finite instances using integers, fractions and rational interval enclosures. It checks ordered spherical grids and schedules, quadratic loss and score identities, the cap and power-mean estimates, and the projected path in four dimensions. It encloses the first two rounds of a three-dimensional ball example with a singleton feasible set, including the change in potential. It also checks mesh parameters and tests small deviations from forced actions. It does not enumerate the full implementation grid or prove the general theorems.

## Building the expanded manuscript

The source includes the figure and bibliography. Use pdfLaTeX with the AMS packages, Latin Modern, geometry, microtype, TikZ and hyperref. Build separately to preserve the archival PDF.

```sh
build_dir=$(mktemp -d)
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
```

## Citation and license

[Citation metadata](CITATION.cff) and [deposit metadata](.zenodo.json) are prepared for a proposed major release, 2.0.0. This revision is unpublished. The date on the manuscript and the first-release date refer to the original work. The DOI above identifies only the first release. The paper and companion materials are available under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
