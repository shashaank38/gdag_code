"""Bitstring manipulation utilities for representing sets of DAG nodes.

Nodes are represented as integers where each bit position corresponds to a
node label (A=0, B=1, C=2, ...). For example, the set {A, C} is represented
as the bitstring 0b101 = 5.

This module provides efficient conversions between bitstring representations
and human-readable letter notation, as well as generators for iterating over
bits and subsets.

Copyright (C) 2014 Matthew F. Pusey
License: GNU General Public License v2 or later (see LICENSE.txt)
"""

import string


def getindex(int bit):
    """Return the position of the lowest set bit in `bit`.

    Parameters
    ----------
    bit : int
        An integer with exactly one bit set.

    Returns
    -------
    int
        The zero-indexed position of the set bit (0 for A, 1 for B, etc.).
    """
    cdef int i
    for i in xrange(26):
        if bit & 1 << i:
            return i


def val2nice(int val):
    """Convert a bitstring to a human-readable letter representation.

    Parameters
    ----------
    val : int
        Bitstring encoding a set of nodes.

    Returns
    -------
    str
        Uppercase letters for each set bit (e.g., 0b101 -> 'AC').
    """
    return "".join([string.ascii_uppercase[i] for i in bitsof(val)])


def nice2val(nice):
    """Convert a letter representation to a bitstring.

    Parameters
    ----------
    nice : str
        Uppercase letters representing nodes (e.g., 'AC').

    Returns
    -------
    int
        Bitstring encoding the set of nodes (e.g., 'AC' -> 0b101 = 5).
    """
    cdef int val = 0
    for i in nice:
        val |= 1 << string.ascii_uppercase.find(i)
    return val


def bitsof(int left):
    """Yield the index positions of all set bits in `left`.

    Parameters
    ----------
    left : int
        Bitstring to decompose.

    Yields
    ------
    int
        Index of each set bit, from lowest to highest.
    """
    cdef int x
    while left:
        x = left & ~(left - 1)
        left &= ~x
        yield getindex(x)


def bitsof_inbits(int left):
    """Yield single-bit masks for each set bit in `left`.

    Parameters
    ----------
    left : int
        Bitstring to decompose.

    Yields
    ------
    int
        A power of two for each set bit (e.g., 1, 2, 4, ...).
    """
    cdef int x
    while left:
        x = left & ~(left - 1)
        left &= ~x
        yield x


def nonemptysubsetsof(int space):
    """Yield all non-empty subsets of the bitstring `space`.

    Iterates in decreasing order, starting from `space` itself.

    Parameters
    ----------
    space : int
        Bitstring defining the universe of elements.

    Yields
    ------
    int
        Each non-empty subset as a bitstring.
    """
    cdef int x = space
    while x:
        yield x
        x = (x - 1) & space


def subsetsof(int space):
    """Yield all subsets of the bitstring `space`, including the empty set.

    Parameters
    ----------
    space : int
        Bitstring defining the universe of elements.

    Yields
    ------
    int
        Each subset as a bitstring, ending with 0 (the empty set).
    """
    cdef int x
    for x in nonemptysubsetsof(space):
        yield x
    yield 0


def propersubsetsof(int space):
    """Yield all proper subsets of the bitstring `space`.

    Parameters
    ----------
    space : int
        Bitstring defining the universe of elements.

    Yields
    ------
    int
        Each proper subset as a bitstring (excludes `space` itself).
    """
    cdef int x = space
    while x:
        x = (x - 1) & space
        yield x
    return x
