#!/usr/bin/env python3
"""Shannon entropy cone construction and conditional independence handling.

Constructs the Shannon entropy cone from the positivity of conditional
entropy H(X|Y) >= 0 and conditional mutual information I(X;Y|Z) >= 0.
These fundamental Shannon-type inequalities define the outer approximation
to the set of achievable entropy vectors.

An entropy vector has 2^N components, one for each subset S of the N
random variables, representing H(S). The vector is indexed by bitstrings:
component i corresponds to H(S) where S is the set encoded by bitstring i.

For example, with N=3 variables {A,B,C}:
    - Index 0b001 = 1 -> H(A)
    - Index 0b011 = 3 -> H(A,B)
    - Index 0b111 = 7 -> H(A,B,C)
    - Index 0b000 = 0 -> H(empty) = 0

Author: Shashaank
"""

import sys
import os
import math

# Add parent directory to path so we can import core modules
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pyximport
pyximport.install()

from enumdags import dag_indeps, implies
from closure import Triplet, closure
from bitfuncs import val2nice, bitsof_inbits, nonemptysubsetsof, subsetsof
from eseparation_functions import parents


# ---------------------------------------------------------------------------
# Elementary entropy vectors
# ---------------------------------------------------------------------------

def conditional_entropy(N, X, Y):
    """Compute the entropy vector for H(X|Y) = H(X,Y) - H(Y).

    Parameters
    ----------
    N : int
        Total number of variables (vector has 2^N components).
    X : int
        Bitstring for the conditioned variable(s).
    Y : int
        Bitstring for the conditioning variable(s).

    Returns
    -------
    list of int
        Entropy vector with +1 at position X|Y and -1 at position Y.
    """
    vec = [0] * (1 << N)
    vec[X | Y] = 1
    vec[Y] = -1
    return vec


def conditional_mutual_information(N, X, Y, Z):
    """Compute the entropy vector for I(X;Y|Z) = H(X,Z) + H(Y,Z) - H(Z) - H(X,Y,Z).

    Parameters
    ----------
    N : int
        Total number of variables.
    X : int
        Bitstring for the first variable.
    Y : int
        Bitstring for the second variable.
    Z : int
        Bitstring for the conditioning set.

    Returns
    -------
    list of int
        Entropy vector representing the conditional mutual information.
    """
    vec = [0] * (1 << N)
    vec[X | Z] = 1
    vec[Y | Z] = 1
    vec[Z] = -1
    vec[X | Y | Z] = -1
    return vec


# ---------------------------------------------------------------------------
# Full Shannon cone construction
# ---------------------------------------------------------------------------

def Conditional_Entropies(N, allnodes):
    """Generate all conditional entropy inequality vectors H(X_i | rest) >= 0.

    For each node X_i, produces the vector for H(X_i | X_{N\\i}) >= 0,
    which states that conditioning cannot increase uncertainty.

    Parameters
    ----------
    N : int
        Total number of variables.
    allnodes : int
        Bitstring of all nodes to consider.

    Returns
    -------
    list of list of int
        One entropy vector per node.
    """
    return [
        conditional_entropy(N, i, allnodes & ~i)
        for i in bitsof_inbits(allnodes)
    ]


def Conditional_Mutual_Informations(N, allnodes):
    """Generate all conditional mutual information inequality vectors.

    Produces vectors for I(X_i; X_j | K) >= 0 for all pairs (i,j) and
    all subsets K of the remaining variables. The total count is
    C(N,2) * 2^(N-2).

    Parameters
    ----------
    N : int
        Total number of variables.
    allnodes : int
        Bitstring of all nodes to consider.

    Returns
    -------
    list of list of int
        One entropy vector per (X_i, X_j, K) triple.
    """
    allnodes_full = allnodes
    vec = []
    for i in bitsof_inbits(allnodes):
        for j in bitsof_inbits(allnodes & ~i):
            for k in subsetsof(allnodes_full & ~i & ~j):
                vec.append(conditional_mutual_information(N, i, j, k))
        # Avoid double-counting by removing i from future first-variable choices
        allnodes = allnodes & ~i
    return vec


def Shannon_Cone(N, allnodes):
    """Construct the full Shannon entropy cone for N variables.

    Combines the conditional entropy and conditional mutual information
    inequalities into a single list of constraint vectors.

    Parameters
    ----------
    N : int
        Total number of variables.
    allnodes : int
        Bitstring of all nodes.

    Returns
    -------
    list of list of int
        All Shannon-type inequality vectors.
    """
    entropies = Conditional_Entropies(N, allnodes)
    mutual_infos = Conditional_Mutual_Informations(N, allnodes)
    return entropies + mutual_infos


# ---------------------------------------------------------------------------
# Conditional independence extraction from GDAGs
# ---------------------------------------------------------------------------

def Iobservable_indeps(par, obs):
    """Extract all observable conditional independences from a GDAG.

    Returns the CI relations as [X, Y, Z] triples (bitstrings) rather
    than Triplet objects, suitable for constructing entropy constraints.

    Parameters
    ----------
    par : iterable of Triplet
        Dominating set of CI relations (from closure computation).
    obs : int
        Bitstring of observable nodes.

    Returns
    -------
    list of [int, int, int]
        Each element is [X, Y, Z] representing <X, Y | Z>.
    """
    result = []
    for i in nonemptysubsetsof(obs):
        for j in nonemptysubsetsof(obs & ~i):
            for k in subsetsof(obs & ~i & ~j):
                ijk = Triplet(i, j, k)
                if implies(par, ijk):
                    result.append([i, j, k])
    return result


def Markov_cond(par, obs, N):
    """Compute the Markov conditions (local CI relations) for a GDAG.

    For each node, finds the CI relation: node is independent of its
    non-descendants given its parents. These correspond to the Markov
    conditions that define the causal cone.

    Parameters
    ----------
    par : list of int
        Parent bitstrings for the GDAG.
    obs : int
        Observable nodes bitstring.
    N : int
        Total number of nodes.

    Returns
    -------
    list of [int, int, int]
        Each element is [node, non_desc, parents] as bitstrings.
    """
    node_parents = []
    markov = []
    k = 0
    strat = dag_indeps(par)
    trips = closure(strat)
    allnodes = (1 << N) - 1

    for i in bitsof_inbits(allnodes):
        node_parents.append(parents(i, par))
        for j in nonemptysubsetsof(allnodes & ~i & ~node_parents[k][0]):
            if implies(trips, Triplet(i, j, node_parents[k][0])):
                markov.append([i, j, node_parents[k][0]])
                break
        k += 1

    return markov


# ---------------------------------------------------------------------------
# I-cone computation
# ---------------------------------------------------------------------------

def I_cone(par, obs, N):
    """Compute the informational cone (I-cone) inequalities.

    The I-cone consists of all entropy inequalities that hold for the
    set of observable conditional independences. These are the constraints
    that any distribution consistent with the observed CI relations must
    satisfy.

    Parameters
    ----------
    par : list of int
        Parent bitstrings for the GDAG.
    obs : int
        Observable nodes bitstring.
    N : int
        Total number of nodes.

    Returns
    -------
    list of list of float
        Non-redundant entropy inequality vectors for the I-cone.
    """
    # Import here to avoid circular dependency
    from entropy.fourier_motzkin import remove_redundancies

    strat = dag_indeps(par)
    trips = closure(strat)
    cond_indep = Iobservable_indeps(trips, obs)
    return remove_redundancies(cond_indep, N, obs, obs)
