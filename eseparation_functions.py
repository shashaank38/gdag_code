#!/usr/bin/env python3
"""E-separation testing and theorem verification for GDAGs.

Implements the e-separation criterion and non-descendant conditions
for testing conditional independence in Generalized DAGs. Provides
functions for both the corrected (new) and original (old) versions
of the e-separation theorem.

References
----------
- Henson, Lal, Pusey. "Theory-independent limits on correlations from
  generalised Bayesian networks", arXiv:1405.2572

Author: Shashaank
"""

import math

import pyximport
pyximport.install()

from enumdags import dag_indeps, implies, enumdags, subsetsof
from closure import Triplet, closure
from bitfuncs import val2nice, bitsof_inbits, nonemptysubsetsof


# ---------------------------------------------------------------------------
# Bitwise utility functions
# ---------------------------------------------------------------------------

def count_bits(number):
    """Return the number of bits needed to represent `number` in binary.

    Parameters
    ----------
    number : int
        A non-negative integer.

    Returns
    -------
    int
        Number of bits (e.g., count_bits(5) = 3 since 5 = 0b101).
    """
    if number != 0:
        return int((math.log(number) / math.log(2)) + 1)
    else:
        return 1


def arr(A):
    """Decompose a bitstring into a list of individual set-bit values.

    Parameters
    ----------
    A : int
        Bitstring encoding a set of nodes.

    Returns
    -------
    list of int
        Each element is a power of two corresponding to a set bit.
        Example: arr(0b101) = [4, 1].
    """
    count = count_bits(A)
    result = []
    while count >= 0:
        if A & (1 << count):
            result.append(2 ** count)
        count -= 1
    return result


def parents(A, par):
    """Get the parent bitstrings for each node set in `A`.

    Parameters
    ----------
    A : int
        Bitstring encoding a set of nodes.
    par : list of int
        Parent array where par[i] is the parent bitstring of node i.

    Returns
    -------
    list of int
        Parent bitstrings for each node in A.
    """
    count = count_bits(A)
    parent_list = []
    while count >= 0:
        if A & (1 << count):
            parent_list.append(par[count])
        count -= 1
    return parent_list


# ---------------------------------------------------------------------------
# Subgraph construction
# ---------------------------------------------------------------------------

def subgraph(par, obs, W):
    """Construct the subgraph obtained by deleting nodes in W.

    Removes all edges to and from nodes specified by the bitstring W.
    This is used for testing e-separation: in the subgraph with W deleted,
    standard d-separation is checked.

    Parameters
    ----------
    par : list of int
        Parent bitstrings for the original GDAG.
    obs : int
        Observable nodes bitstring.
    W : int
        Bitstring of nodes to delete.

    Returns
    -------
    list of int
        Modified parent array with nodes in W removed.
    """
    new_par = par[:]
    for i in range(len(par)):
        if W & (1 << i):
            # Node is deleted: remove all its parent links
            new_par[i] = 0b0
        else:
            # Remove deleted nodes from parent lists
            new_par[i] = par[i] & ~W
    return new_par


# ---------------------------------------------------------------------------
# E-separation and non-descendant conditions
# ---------------------------------------------------------------------------

def eseparation(X, Y, Z, W, par, obs):
    """Test e-separation of X and Y given Z after deleting nodes W.

    E-separation holds if X and Y are d-separated given Z in the subgraph
    obtained by deleting all nodes in W.

    Parameters
    ----------
    X : int
        Bitstring for the first set of variables.
    Y : int
        Bitstring for the second set of variables.
    Z : int
        Bitstring for the conditioning set.
    W : int
        Bitstring for the set of deleted nodes.
    par : list of int
        Parent bitstrings for the GDAG.
    obs : int
        Observable nodes bitstring.

    Returns
    -------
    bool
        True if X and Y are e-separated given Z (with W deleted).
    """
    triplet = Triplet(X, Y, Z)
    new_par = subgraph(par, obs, W)
    strat = dag_indeps(new_par)
    trips = closure(strat)
    return implies(trips, triplet)


def nondescendant(Z, W, obs, par):
    """Check that no node in Z is a descendant of any node in W.

    This condition is required by the e-separation theorem: we need
    to verify that Z contains no descendants of W for the theorem
    to apply.

    Parameters
    ----------
    Z : int
        Bitstring for the conditioning set.
    W : int
        Bitstring for the deleted nodes.
    obs : int
        Observable nodes bitstring.
    par : list of int
        Parent bitstrings.

    Returns
    -------
    bool
        True if no node in Z is a descendant of any node in W.
    """
    z_nodes = arr(Z)
    w_nodes = arr(W)
    parent_list = parents(W, par)
    strat = dag_indeps(par)
    trips = closure(strat)

    if Z == 0 or W == 0:
        return True

    for i in range(len(z_nodes)):
        for j in range(len(w_nodes)):
            if z_nodes[i] not in subsetsof(parent_list[j]):
                if not implies(trips, Triplet(z_nodes[i], w_nodes[j], parent_list[j])):
                    return False
    return True


# ---------------------------------------------------------------------------
# Theorem verification
# ---------------------------------------------------------------------------

def new_theorem(X, Y, Z, W, par, obs):
    """Test the corrected e-separation theorem conditions.

    Checks whether (X, Y, Z, W) satisfy the corrected e-separation
    theorem for the given GDAG. If True, this provides evidence that
    the GDAG is "interesting" (C != I cannot be ruled out).

    The conditions are:
    1. X and Y are e-separated given Z (with W deleted)
    2. No node in Z is a descendant of W
    3. <X, Y | S> does not hold for any subset S of observed nodes

    Parameters
    ----------
    X : int
        First variable set (bitstring).
    Y : int
        Second variable set (bitstring).
    Z : int
        Conditioning set (bitstring).
    W : int
        Deleted node set (bitstring).
    par : list of int
        Parent bitstrings.
    obs : int
        Observable nodes bitstring.

    Returns
    -------
    bool or None
        True if the theorem conditions are met, None otherwise.
    """
    strat = dag_indeps(par)
    trips = closure(strat)

    if X == 0 or Y == 0:
        return None

    if eseparation(X, Y, Z, W, par, obs) and nondescendant(Z, W, obs, par):
        for S in subsetsof(obs):
            if implies(trips, Triplet(X, Y, S)):
                return False
        return True
    return None


def old_theorem(X, Y, Z, W, par, obs):
    """Test the original (incorrect) e-separation theorem conditions.

    This implements the original theorem from Jacques' formulation,
    which was later found to be incorrect. Kept for comparison purposes.

    The difference from new_theorem is in condition 3: instead of checking
    all subsets of obs, this only checks subsets of (Z | S) for S in
    subsets of W.

    Parameters
    ----------
    X, Y, Z, W : int
        Variable sets as bitstrings.
    par : list of int
        Parent bitstrings.
    obs : int
        Observable nodes bitstring.

    Returns
    -------
    bool or None
        True if the theorem conditions are met, None otherwise.
    """
    strat = dag_indeps(par)
    trips = closure(strat)

    if X == 0 or Y == 0:
        return None

    if eseparation(X, Y, Z, W, par, obs) and nondescendant(Z, W, obs, par):
        for S in subsetsof(W):
            if implies(trips, Triplet(X, Y, Z | S)):
                return False
        return True
    return None


# ---------------------------------------------------------------------------
# Batch GDAG analysis
# ---------------------------------------------------------------------------

def find_potentially_interesting(n, num_processes):
    """Find GDAGs that can be verified as interesting by the new theorem.

    Enumerates all interesting GDAGs of size n and attempts to verify
    each one using the corrected e-separation theorem with single-element
    X and Y sets.

    Parameters
    ----------
    n : int
        Number of nodes.
    num_processes : int
        Number of parallel processes for enumeration.
    """
    interesting_gdags = enumdags(n, num_processes)
    count = 0

    for gdag in interesting_gdags:
        obs = gdag[1]
        parent = gdag[0]

        # Search for (X, Y, Z, W) that satisfy the theorem
        found = False
        for x in subsetsof(obs):
            for y in subsetsof(obs & ~x):
                for z in subsetsof(obs & ~x & ~y):
                    w = obs & ~x & ~y & ~z
                    # Restrict to single-element X and Y
                    if len(arr(x)) == 1 and len(arr(y)) == 1:
                        if new_theorem(x, y, z, w, parent, obs):
                            print(
                                [[val2nice(i) for i in parent], val2nice(obs)],
                                "  is interesting"
                            )
                            print(
                                "The required (X,Y,Z,W) are:",
                                "(", val2nice(x), ",", val2nice(y), ",",
                                val2nice(z), ",", val2nice(w), ")"
                            )
                            count += 1
                            found = True
                            break
                else:
                    continue
                break
            else:
                continue
            break

        if not found:
            print(
                [[val2nice(i) for i in parent], val2nice(obs)],
                "   could not be checked"
            )

    print("Number of interesting GDAGs verified:", count)
