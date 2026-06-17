# OCMWOA: Orthogonal Learning and Collaborative Subspace Mutation Enhanced Whale Optimization Algorithm

MATLAB implementation of the OCMWOA algorithm.

## Overview

OCMWOA enhances the standard Whale Optimization Algorithm (WOA) with three novel mechanisms:

1. **Collaborative Subspace Mutation (CSM)** — Attention-guided subspace selection with Thompson-sampling-based strategy adaptation (orthogonal rotation vs. differential mutation within subspaces)
2. **Orthogonal Learning (OL)** — Orthogonal experimental design for efficient global exploration and escaping local optima

## File Structure

```
OCMWOA_opensource/
├── OCMWOA.m                    % Proposed algorithm (main function)
├── WOA.m                       % Standard WOA baseline (for comparison)
├── ThompsonSampling.m          % Thompson Sampling bandit for strategy selection
├── Con_OEDCanSolution2_woa.m   % Orthogonal Experimental Design (OL mechanism)
├── Get_QDOA.m                  % Orthogonal array generation
├── GetRan3.m                   % Random index selection helper
├── initialization.m            % Population initialization
├── main.m                      % Standalone demo script
└── README.md                   % This file
```

## Requirements

- MATLAB R2017b or later
- Statistics and Machine Learning Toolbox (for `datasample` and `betarnd`)

## Quick Start

Run `main.m` to compare the standard WOA baseline against OCMWOA on a benchmark function (default: Rotated Rastrigin, D=30) and plot both convergence curves:

```matlab
>> main
```

## Usage

```matlab
[best_pos, convergence, FEs] = OCMWOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj);
```

`WOA.m` has the same interface, so the two can be swapped directly for comparison.

| Parameter | Description |
|-----------|-------------|
| `SearchAgents_no` | Population size |
| `Max_iter` | Maximum number of iterations (the search loop is governed by `t`, as in the paper) |
| `lb` | Lower bound (scalar or vector) |
| `ub` | Upper bound (scalar or vector) |
| `dim` | Problem dimensionality |
| `fobj` | Handle to objective function |

`FEs` (3rd output, optional) is the number of objective evaluations actually consumed.

## Custom Objective Function

You can use OCMWOA with any minimization problem:

```matlab
lb = -100 * ones(1, 30);
ub =  100 * ones(1, 30);
fobj = @(x) sum(x.^2);  % Sphere function
[best, curve] = OCMWOA(30, 500, lb, ub, 30, fobj);   % 30 agents, 500 iterations
```

## Reproducibility

Set `rng(seed)` before calling OCMWOA for deterministic results.

## Notes for Readers

- **Iteration-based loop**: The main loop and all decay terms (Eqs. (5), (17), (19), (27)) use the iteration counter `t/Max_iter`, exactly as written in the paper. The third output `FEs` reports the number of objective evaluations actually consumed (OCMWOA spends more than WOA per iteration, since the CSM and OL mechanisms add extra evaluations — see the cost trade-off discussion in the paper).
- **Equation cross-references**: Inline comments in `OCMWOA.m` and the helper functions tag each step with the corresponding equation number in the paper (Eqs. (1)–(31)) and Algorithms 1–3, so the code can be read alongside the manuscript.
