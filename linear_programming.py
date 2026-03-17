#!/usr/bin/env python3
"""MOSEK linear programming wrapper for entropy cone computations.

Provides a simplified interface to the MOSEK optimizer for solving
linear programs of the form:

    minimize    c^T x
    subject to  A x <= b
                x free (unbounded)

This is used throughout the project for:
- Removing redundant inequalities from entropy cones
- Fourier-Motzkin variable elimination
- Checking if entropy vectors satisfy cone constraints

Requirements
------------
MOSEK optimization library (https://www.mosek.com/)
"""

import sys
import mosek


# Initialize the MOSEK environment once (reused across all calls)
_env = mosek.Env()


def linprog_mosek(objective, constraints, bounds):
    """Solve a linear program using the MOSEK optimizer.

    Minimizes c^T x subject to Ax <= b, where x is free (unbounded).

    Parameters
    ----------
    objective : list of float
        Coefficient vector c (length n).
    constraints : list of list of float
        Constraint matrix A (m x n), where each row is one constraint.
    bounds : list of float
        Right-hand side vector b (length m).

    Returns
    -------
    float
        The optimal objective value if a solution exists.
        Returns -1 if the problem is infeasible or the solution status
        is unknown.

    Examples
    --------
    >>> linprog_mosek([3, 1, 5, 1],
    ...              [[3, 1, 2, 0], [2, 1, 3, 1], [0, 2, 0, 3]],
    ...              [0, 0, 0])
    0.0
    """
    num_vars = len(objective)
    num_constraints = len(constraints)

    with _env.Task(0, 0) as task:
        # Set up dimensions
        task.appendcons(num_constraints)
        task.appendvars(num_vars)

        # Set constraint bounds: A_i x <= b_i
        for i in range(num_constraints):
            task.putconbound(i, mosek.boundkey.up, 0.0, bounds[i])

        # Set objective coefficients and free variable bounds
        for j in range(num_vars):
            task.putcj(j, objective[j])
            task.putvarbound(j, mosek.boundkey.fr, 0.0, 0.0)

        # Set constraint matrix entries (only non-zero values)
        for i in range(num_constraints):
            for j in range(num_vars):
                if constraints[i][j] != 0:
                    task.putaij(i, j, constraints[i][j])

        # Solve
        task.putobjsense(mosek.objsense.minimize)
        task.optimize()

        # Extract solution
        solsta = task.getsolsta(mosek.soltype.bas)

        if solsta == mosek.solsta.optimal:
            xx = [0.0] * num_vars
            task.getxx(mosek.soltype.bas, xx)
            optimal_value = sum(xx[i] * objective[i] for i in range(num_vars))
            return optimal_value
        else:
            # Infeasible, unbounded, or unknown
            return -1
