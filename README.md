# Critical behaviour of the percolation transitions of the contact process on regular trees

Zenodo: [doi:10.5281/zenodo.25627134](https://doi.org/10.5281/zenodo.25627134) (all versions).

Yitzchak Shmalo

## Abstract

For the contact process on the d-regular tree in its upper invariant law, Fernley and Jacob studied the threshold λ_p above which the infected vertices percolate and the threshold λ_p^c below which the healthy vertices percolate, and asked how the two percolation probabilities behave at these thresholds. We show that above the survival threshold a finite infection has exponential moments and all local probabilities are real analytic in the infection rate λ, and that percolation of either kind is decided by the exponential rate at which a long geodesic path is entirely healthy or entirely infected. For every d ≥ 3 the healthy percolation probability is at most a constant times λ_p^c − λ, and λ_p^c ≥ 1 − 1/d. For d ≥ 100 it is also at least a constant times λ_p^c − λ, so it is not differentiable at the threshold, and the radius and the volume of the critical healthy cluster have the tails 1/n and N^(−1/2). As d → ∞ we prove λ_p^c = 1 + 1/(3d²) + O(d⁻³) and λ_p = 1/d + coth(1)/d² + o(d⁻²), and for all large d the infected percolation probability is at least a constant times λ − λ_p near the threshold. So in large degree neither transition has a derivative at its threshold.

## Files

- [`main.pdf`](main.pdf), `main.tex`: the paper.
- `code/`: the four programs behind the section on numerical checks. No proof depends on them.
- `data/`: their output.

## Running the checks

Python 3, standard library only. From the repository root:

    python code/kp_check.py
    python code/recursion_check.py
    python code/pressure_check.py
    python code/thinning_check.py

## Related work

The questions are from N. Fernley and E. Jacob, Percolation of the contact process on the regular tree, arXiv:2609.09972. Continuity of both transitions is proved in an earlier paper, https://doi.org/10.5281/zenodo.24993803.
