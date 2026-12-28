# The Sharp Violation Exponent in Constrained Online Convex Optimization

Qian Peng and Peiwei Wu · v1.0.0 · December 28, 2026

Corresponding author — Qian Peng (<qianpeng@student.unimelb.edu.au>)

## Main result

For fixed dimension $d \ge 2$ and fixed $C \ge 4d+7$, the minimax cumulative positive constraint violation under a worst-case static regret budget of $C\sqrt{T\log T}$ satisfies

$$
\mathcal V_d(T,C)=\Theta_d\!\left((\log T)^{(d-1)/(d+1)}\right).
$$

The constants in this rate depend only on $d$. The upper bound holds for every $T \ge 2$. The lower bound holds for sufficiently large $T$, with a threshold that can depend on $d$ and $C$. The coefficient $4d+7$ is sufficient for the upper bound.

A deterministic learner knows the horizon and plays in the Euclidean unit ball. After observing the action, the adversary reveals a convex 1-Lipschitz loss and a convex 1-Lipschitz constraint in full. All constraints share a feasible point. Regret compares with the best fixed jointly feasible action. Violation sums the positive parts of the constraint values, so slack on one round cannot cancel a violation on another. The policy uses exact integration and allows a singleton feasible set.

Read [the paper](main.pdf) for the theorem and proof. Section 2 constructs the adversary. Sections 3–5 bound the number and depths of violations above $1/T$. Section 6 explains why the policy uses different weights for the action and the potential.

## Check the release

Run both commands from the release directory. The verifier requires Python 3.9 or newer and only the standard library. It uses no network access or external data.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The checksum command reports `OK` for six files, including `.zenodo.json`. The script runs six groups of finite checks and ends with `PASS all finite checks` on success. Both commands should exit with status 0.

| Check | Coverage |
| --- | --- |
| Spherical grid and phase lengths | 1,978 phases and 636,904 ordered pairs of earlier and later phases |
| Scalar potential bounds | 320 updates, including 32 strict crossings of zero |
| Directional mass | 192 exact cone cases with axial or transverse scales down to $2^{-256}$ |
| Adaptive play on the three-dimensional ball | Three cuts and 61 zero rounds with a single feasible action |
| Weighted updates | 18 linear and 18 hinge losses, including a check with the alternative center |
| Cap geometry and exponent | 19 cap heights and dimensions 2 through 64 |

The script uses integers, fractions, and rational enclosures of exponentials. The analytical proof establishes the bounds for all admissible inputs.

## Build the paper

The [LaTeX source](main.tex) includes the diagram and bibliography. Use pdfLaTeX with the AMS packages, Latin Modern, geometry, microtype, TikZ, and hyperref. The release was built with TeX Live 2026. Build in a temporary directory to keep the checksummed files intact.

```sh
build_dir=$(mktemp -d)
export SOURCE_DATE_EPOCH=1798459200
export FORCE_SOURCE_DATE=1
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
```

## Citation and license

[Citation metadata](CITATION.cff) and [Zenodo metadata](.zenodo.json) accompany this release. The paper and companion materials are available under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
