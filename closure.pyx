"""Conditional independence representation and semigraphoid closure.

Implements the Triplet class for representing conditional independence (CI)
relations of the form <A, B | C> (meaning A is independent of B given C),
and the semigraphoid closure algorithm based on:

    Studeny, M. "Complexity of Structural Models"
    http://citeseerx.ist.psu.edu/viewdoc/summary?doi=10.1.1.47.4379

The closure operation computes the dominating set of all CI relations that
can be derived from a given set using the semigraphoid axioms.

Copyright (C) 2014 Matthew F. Pusey (see LICENSE.txt)
"""

import cython
import pyximport
pyximport.install()
from bitfuncs import val2nice


cdef class Triplet:
    """Represents a conditional independence relation <A, B | C>.

    A CI relation <A, B | C> states that the set of variables A is
    conditionally independent of the set B, given the conditioning set C.
    All sets are encoded as bitstrings.

    Attributes
    ----------
    A : int
        Bitstring for the first independent set.
    B : int
        Bitstring for the second independent set.
    C : int
        Bitstring for the conditioning set.
    """
    cdef int A
    cdef int B
    cdef int C
    cdef int myhash

    def __init__(self, int A, int B, int C):
        """Create the CI relation <A, B | C>.

        Parameters
        ----------
        A : int
            Bitstring for the first set of variables.
        B : int
            Bitstring for the second set of variables.
        C : int
            Bitstring for the conditioning set.
        """
        self.A = A
        self.B = B
        self.C = C

    cdef Triplet sym(Triplet self):
        """Return the symmetric relation <B, A | C>."""
        return self.__class__(self.B, self.A, self.C)

    def __repr__(self):
        return "< %s , %s | %s >" % (
            val2nice(self.A), val2nice(self.B), val2nice(self.C))

    def __mul__(Triplet u, Triplet v):
        """Composition operator according to Definition 8 in Studeny.

        Combines two CI relations to derive a new one using the
        semigraphoid axioms.

        Parameters
        ----------
        u, v : Triplet
            Two CI relations to compose.

        Returns
        -------
        Triplet or None
            The derived CI relation, or None if composition is not applicable.
        """
        cdef int A = u.A, B = u.B, C = u.C
        cdef int I = v.A, J = v.B, K = v.C
        cdef int ABC = A | B | C, IJK = I | J | K

        if (C & ~IJK) or (K & ~(ABC)):
            return None
        if ((A & I) == 0) or (((J & ~C) | (B & IJK)) == 0):
            return None

        return u.__class__(A & I, (J & ~C) | (B & IJK), C | (A & K))

    def __hash__(self):
        return self.myhash

    def __richcmp__(Triplet u, Triplet v, int op):
        """Comparison operators for CI relations.

        The '<' operator implements the domination relation from Definition 7:
        u < v means u is dominated by v (v implies u).
        """
        cdef int X = u.A, Y = u.B, Z = u.C
        cdef int A = v.A, B = v.B, C = v.C

        # Domination relation (Definition 7)
        if op == 0:
            return ((X & ~A) == 0) and ((Y & ~B) == 0) and \
                ((C & ~Z) == 0) and ((Z & ~(A | B | C)) == 0)
        # Equality
        if op == 2:
            return X == A and Y == B and Z == C
        # Inequality
        if op == 3:
            return X != A or Y != B or Z != C


def closure(input_trips):
    """Compute the dominating set for the semigraphoid closure.

    Given a set of CI relations, computes all CI relations that can be
    derived using the semigraphoid axioms (symmetry and composition),
    then reduces to a dominating set (Theorem 1 in Studeny).

    Parameters
    ----------
    input_trips : iterable of Triplet
        Initial set of CI relations.

    Returns
    -------
    set of Triplet
        The dominating set of the semigraphoid closure.
    """
    trips = set(input_trips)
    old = set()
    cdef Triplet u, v, ustv

    while old != trips:
        old = trips.copy()

        # Apply symmetry: <A, B | C> implies <B, A | C>
        for u in old:
            trips.add(u.sym())

        # Apply composition: combine all pairs
        cpy = trips.copy()
        for u in cpy:
            for v in cpy:
                ustv = u * v
                if ustv is not None:
                    trips.add(ustv)

        # Remove dominated elements
        cpy = trips.copy()
        for u in cpy:
            for v in cpy:
                if u < v and u != v and v in trips:
                    trips.discard(u)

    return trips
