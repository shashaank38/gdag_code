#!/usr/bin/env python3
"""Compute and compare C-cone and I-cone for specific GDAGs.

For a given GDAG, computes:
1. The informational cone (I-cone) from observable CI relations
2. The causal cone (C-cone) via Fourier-Motzkin elimination
3. The "interesting" inequalities in C but not in I

These interesting inequalities are the entropic constraints that go
beyond conditional independence and characterize the causal structure.

Usage
-----
    python compute_entropy_cones.py

Edit the GDAG definition at the bottom to analyze different graphs.
"""

import sys
import os
import time

# Add parent directory to path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pyximport
pyximport.install()

from bitfuncs import val2nice
from entropy.fourier_motzkin import gdag_cone, format_inequalities


def analyze_gdag(par, allnodes, obs, N, name=""):
    """Compute and display the interesting inequalities for a GDAG.

    Parameters
    ----------
    par : list of int
        Parent bitstrings.
    allnodes : int
        Bitstring of all nodes.
    obs : int
        Observable nodes bitstring.
    N : int
        Number of nodes.
    name : str, optional
        Human-readable name for the GDAG.
    """
    par_nice = [val2nice(p) for p in par]
    obs_nice = val2nice(obs)

    print(f"\nAnalyzing GDAG: {name}")
    print(f"  Parents:    {par_nice}")
    print(f"  Observable: {obs_nice}")
    print(f"  Nodes:      {N}")
    print("-" * 60)

    start = time.time()
    interesting = gdag_cone(par, allnodes, obs, N)
    elapsed = time.time() - start

    if interesting:
        print(f"\nFound {len(interesting)} interesting inequalities:")
        formatted = format_inequalities(interesting, N)
        for i, ineq in enumerate(formatted):
            # Show only non-zero terms
            nonzero = [term for term in ineq if not term.startswith('0')]
            print(f"  [{i+1}] {' + '.join(nonzero)}")
    else:
        print("\nNo interesting inequalities found (C = I for this GDAG).")

    print(f"\nTime elapsed: {elapsed:.2f}s")


if __name__ == '__main__':
    # Example: Instrumental GDAG (4 nodes)
    analyze_gdag(
        par=[0b0, 0b0, 0b11, 0b101],
        allnodes=0b1111,
        obs=0b1110,
        N=4,
        name="Instrumental (4-node)"
    )
