#!/usr/bin/env python3
"""Fourier-Motzkin elimination with acceleration techniques.

Implements Fourier-Motzkin (FM) variable elimination for systems of
linear inequalities, along with two acceleration heuristics that
significantly reduce the number of redundant inequalities generated.

Fourier-Motzkin elimination projects out a variable from a system of
inequalities by combining all pairs of inequalities where that variable
appears with opposite signs. The result is a new system in fewer variables.

Acceleration techniques:
    - Advantage 1: At each step, eliminate the variable that produces the
      fewest new inequality pairs (minimizes combinatorial explosion).
    - Advantage 2: At each step, try eliminating each candidate variable
      in parallel and pick the one that yields the smallest non-redundant
      system (more expensive but often better results).

Author: Shashaank
"""

import sys
import os
import time
from multiprocessing import Pool

# Add parent directory to path so we can import core modules
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pyximport
pyximport.install()

from bitfuncs import bitsof_inbits, nonemptysubsetsof, val2nice
from linear_programming import linprog_mosek
from entropy.shannon_cone import (
    Shannon_Cone,
    conditional_mutual_information,
    Markov_cond,
    Iobservable_indeps,
    I_cone,
)
from enumdags import dag_indeps, implies
from closure import Triplet, closure


# ---------------------------------------------------------------------------
# Matrix operations for inequality manipulation
# ---------------------------------------------------------------------------

def matrix_round(matrix, tolerance=1e-9):
    """Round near-zero elements in a vector to exactly zero.

    Parameters
    ----------
    matrix : list of float
        The vector to round.
    tolerance : float, optional
        Values with absolute value below this threshold are set to zero.

    Returns
    -------
    list of float
        The rounded vector.
    """
    return [0 if abs(x) < tolerance else x for x in matrix]


def matrix_manipulate(matrix1, matrix2, position):
    """Eliminate a variable by combining two inequality vectors.

    Given two inequalities and a variable position, produces a new
    inequality where the coefficient at `position` is zero. This is
    the fundamental operation in Fourier-Motzkin elimination.

    The combination is: row1 - (a1/a2) * row2, where a1 and a2 are
    the coefficients at `position` in the two rows.

    Parameters
    ----------
    matrix1 : list of float
        First inequality vector.
    matrix2 : list of float
        Second inequality vector.
    position : int
        Index of the variable to eliminate.

    Returns
    -------
    list of float
        New inequality vector with zero coefficient at `position`.
    """
    # Pad shorter vector with zeros if lengths differ
    len_diff = len(matrix1) - len(matrix2)
    if len_diff > 0:
        matrix2 = matrix2 + [0] * len_diff
    elif len_diff < 0:
        matrix1 = matrix1 + [0] * (-len_diff)

    ratio = matrix1[position] / matrix2[position]

    if ratio > 0.0:
        result = [matrix1[j] - abs(ratio) * matrix2[j] for j in range(len(matrix1))]
    elif ratio < 0.0:
        result = [matrix1[j] + abs(ratio) * matrix2[j] for j in range(len(matrix1))]
    else:
        return matrix_round(matrix1)

    return matrix_round(result)


# ---------------------------------------------------------------------------
# Redundancy removal
# ---------------------------------------------------------------------------

def remove_redundancies(cond_indep, N, allnodes, obs):
    """Remove redundant inequalities from a system.

    Given conditional independence relations, constructs the Shannon
    cone constraints and removes any inequality that is implied by
    the remaining inequalities (checked via linear programming).

    An inequality c^T x >= 0 is redundant if min c^T x >= 0 subject
    to all other inequalities being satisfied.

    Parameters
    ----------
    cond_indep : list of [int, int, int]
        CI relations as [X, Y, Z] triples.
    N : int
        Total number of variables.
    allnodes : int
        Bitstring of all nodes.
    obs : int
        Observable nodes bitstring.

    Returns
    -------
    list of list of float
        Non-redundant inequality vectors.
    """
    shannon_cone = Shannon_Cone(N, allnodes)
    negated_cone = [[-x for x in row] for row in shannon_cone]

    # Add conditional independence constraints
    for ci in cond_indep:
        negated_cone.append(conditional_mutual_information(N, ci[0], ci[1], ci[2]))

    total_list = negated_cone[:]
    idx = 0

    for inequality in negated_cone:
        # Check if this inequality is redundant given all others
        objective = [-x for x in inequality]
        remaining = total_list[:]
        remaining.pop(idx)
        rhs = [0] * len(remaining)

        result = linprog_mosek(objective, remaining, rhs)

        if result > -0.5:
            # Inequality is redundant (minimum is non-negative)
            total_list.remove(inequality)
        else:
            idx += 1

    # Negate back to get >= 0 form
    return [[-x for x in row] for row in total_list]


# ---------------------------------------------------------------------------
# Fourier-Motzkin elimination
# ---------------------------------------------------------------------------

def Fourier_Motzkin(matrix, position):
    """Eliminate a variable using Fourier-Motzkin elimination.

    Removes the variable at index `position` from the system of
    inequalities by combining all pairs where the variable appears
    with opposite signs, and keeping inequalities where it is zero.
    Then removes redundant inequalities from the result.

    Parameters
    ----------
    matrix : list of list of float
        System of inequality vectors (each represents c^T x >= 0).
    position : int
        Index of the variable to eliminate.

    Returns
    -------
    list of list of float
        Reduced system with the variable eliminated and redundancies removed.
    """
    result = []

    # Step 1: Combine pairs with opposite signs at `position`
    for i in range(len(matrix)):
        for j in range(i + 1, len(matrix)):
            if matrix[i][position] * matrix[j][position] < 0.0:
                result.append(matrix_manipulate(matrix[i], matrix[j], position))

        # Keep inequalities where the variable coefficient is zero
        if matrix[i][position] == 0:
            result.append(matrix[i])

    # Step 2: Remove redundant inequalities using LP
    working = result[:]
    k = 0
    while k < len(result):
        candidate = [x for x in working[k]]
        working.pop(k)

        if len(working) > 0:
            rhs = [0] * len(working)
            negated = [[-x for x in row] for row in working]
            opt_val = linprog_mosek(candidate, negated, rhs)

            if opt_val > -0.5:
                # Candidate is redundant
                result.pop(k)
                working = result[:]
            else:
                k += 1
                working = result[:]

            # Remove all-zero rows
            for row in working:
                if all(v == 0.0 for v in row):
                    result.remove(row)
                    working = result[:]
        else:
            k += 1

    return result


# ---------------------------------------------------------------------------
# Acceleration heuristics
# ---------------------------------------------------------------------------

def advantage1(inequalities_list, variables_to_eliminate):
    """Choose the variable whose elimination produces fewest new pairs.

    Counts the number of pairs of inequalities where each candidate
    variable appears with opposite signs, and returns the variable
    with the minimum count.

    Parameters
    ----------
    inequalities_list : list of list of float
        Current system of inequalities.
    variables_to_eliminate : list of int
        Candidate variable indices.

    Returns
    -------
    int
        The index of the best variable to eliminate next.
    """
    pair_counts = []

    for var_idx in variables_to_eliminate:
        count = 0
        for i in range(len(inequalities_list)):
            for j in range(i + 1, len(inequalities_list)):
                if inequalities_list[i][var_idx] * inequalities_list[j][var_idx] < 0.0:
                    count += 1
        pair_counts.append(count)

    best = pair_counts.index(min(pair_counts))
    return variables_to_eliminate[best]


def advantage2(inequalities_list, variables_to_eliminate):
    """Choose the variable whose elimination yields the smallest result.

    Performs FM elimination for each candidate variable in parallel
    and selects the one that produces the smallest non-redundant system.

    Parameters
    ----------
    inequalities_list : list of list of float
        Current system of inequalities.
    variables_to_eliminate : list of int
        Candidate variable indices.

    Returns
    -------
    tuple of (list, int)
        (resulting_system, index_of_chosen_variable).
    """
    # Build arguments for parallel execution
    args = [(inequalities_list, var) for var in variables_to_eliminate]

    if __name__ == '__main__':
        with Pool(min(len(args), 125)) as pool:
            results = list(pool.starmap(Fourier_Motzkin, args))
    else:
        # Fallback to sequential execution
        results = [Fourier_Motzkin(ineqs, var) for ineqs, var in args]

    sizes = [len(r) for r in results]
    best_idx = sizes.index(min(sizes))

    return results[best_idx], best_idx


# ---------------------------------------------------------------------------
# Cone computation and comparison
# ---------------------------------------------------------------------------

def C_cone(par, allnodes, obs, N):
    """Compute the causal cone (C-cone) inequalities.

    The C-cone is obtained by:
    1. Computing Markov conditions (local CI relations)
    2. Building the Shannon cone with these constraints
    3. Removing redundancies
    4. Eliminating all unobserved variables via Fourier-Motzkin

    Uses advantage1 heuristic for variable elimination ordering.

    Parameters
    ----------
    par : list of int
        Parent bitstrings for the GDAG.
    allnodes : int
        Bitstring of all nodes.
    obs : int
        Observable nodes bitstring.
    N : int
        Total number of nodes.

    Returns
    -------
    list of list of float
        Non-redundant entropy inequality vectors for the C-cone
        (only over observed variables).
    """
    cond_indep = Markov_cond(par, obs, N)
    inequalities = remove_redundancies(cond_indep, N, allnodes, obs)

    # Second pass: remove redundancies within the result
    working = inequalities[:]
    idx = 0
    for i in range(len(inequalities)):
        remaining = working[:]
        remaining.pop(idx)
        remaining = [[-x for x in row] for row in remaining]
        rhs = [0] * len(remaining)
        result = linprog_mosek(inequalities[i], remaining, rhs)
        if result > -0.5:
            working.remove(inequalities[i])
        else:
            idx += 1
    inequalities = working[:]

    # Identify variables involving unobserved nodes
    variables_to_eliminate = []
    for bit in bitsof_inbits(allnodes & ~obs):
        j = bit
        while j <= (2 ** N):
            if bit in nonemptysubsetsof(j):
                if j not in variables_to_eliminate:
                    variables_to_eliminate.append(j)
            j += 1

    # Eliminate unobserved variables using advantage1 heuristic
    for _ in range(len(variables_to_eliminate)):
        chosen = advantage1(inequalities, variables_to_eliminate)
        inequalities = Fourier_Motzkin(inequalities, chosen)
        variables_to_eliminate.remove(chosen)

    return inequalities


def gdag_cone(par, allnodes, obs, N):
    """Find entropy inequalities in the C-cone but not the I-cone.

    These are the "interesting" inequalities that distinguish the
    causal model from the purely informational one. If non-empty,
    the GDAG has constraints beyond what conditional independence
    alone implies.

    Parameters
    ----------
    par : list of int
        Parent bitstrings for the GDAG.
    allnodes : int
        Bitstring of all nodes.
    obs : int
        Observable nodes bitstring.
    N : int
        Total number of nodes.

    Returns
    -------
    list of list of float
        Inequality vectors that are in C but not in I.
    """
    i_cone = I_cone(par, obs, N)
    c_cone = C_cone(par, allnodes, obs, N)

    # Check each C-cone inequality against the I-cone
    interesting = []
    negated_i = [[-x for x in row] for row in i_cone]
    rhs = [0] * len(i_cone)

    for ineq in c_cone:
        result = linprog_mosek(ineq, negated_i, rhs)
        if result <= -0.5:
            interesting.append(ineq)

    return interesting


def format_inequalities(inequality_list, N):
    """Convert numerical inequality vectors to human-readable form.

    Parameters
    ----------
    inequality_list : list of list of float
        Inequality vectors to format.
    N : int
        Number of variables.

    Returns
    -------
    list of list of str
        Each inequality as a list of "coefficient * H(subset)" strings.
    """
    formatted = []
    num_components = 2 ** N
    for ineq in inequality_list:
        terms = []
        for j in range(num_components):
            terms.append(str(ineq[j]) + val2nice(j))
        formatted.append(terms)
    return formatted
