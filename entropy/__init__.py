"""Entropy cone computation and Fourier-Motzkin elimination.

This package provides tools for computing Shannon entropy cones,
performing Fourier-Motzkin variable elimination, and comparing
the causal (C) and informational (I) cones of GDAGs.
"""

from entropy.shannon_cone import (
    conditional_entropy,
    conditional_mutual_information,
    Conditional_Entropies,
    Conditional_Mutual_Informations,
    Shannon_Cone,
    Iobservable_indeps,
    Markov_cond,
    I_cone,
)

from entropy.fourier_motzkin import (
    Fourier_Motzkin,
    remove_redundancies,
    advantage1,
    advantage2,
    C_cone,
    gdag_cone,
)
