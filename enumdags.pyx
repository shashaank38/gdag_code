"""GDAG enumeration and classification of causal vs. informational cones.

Enumerates Generalized Directed Acyclic Graphs (GDAGs) and determines
whether the causal cone C equals the informational cone I for each GDAG.
Based on the sufficient condition from Theorem 26 and the reducibility
criteria from Appendix D in:

    Henson, Lal, Pusey. "Theory-independent limits on correlations from
    generalised Bayesian networks", arXiv:1405.2572

A GDAG is represented as (n, par, obs) where:
    - n: number of nodes (labeled 0..n-1)
    - par: list where par[i] is a bitstring of node i's parents
    - obs: bitstring indicating which nodes are observable

Copyright (C) 2014 Matthew F. Pusey (see LICENSE.txt)
"""

import itertools, multiprocessing
from bitfuncs import *
from closure import *


# ---------------------------------------------------------------------------
# Core algorithm: sufficient condition for C = I
# ---------------------------------------------------------------------------

cdef bint trystrat(int n, int obs, strat, substrat, dec_nodes, np,
        int not_dec_nodes, downstream, iobs):
    """Try a specific ordering for the sufficient condition (Theorem 26).

    Implements steps 2-3 of Appendix C. Checks whether a particular choice
    of root nodes and ordering proves C = I for this GDAG.

    Parameters
    ----------
    n : int
        Number of nodes.
    obs : int
        Bitstring of observable nodes.
    strat : tuple
        Choices of root nodes, one per tricky node.
    substrat : tuple
        Permutation ordering for the tricky nodes.
    dec_nodes : list of int
        Indices of "tricky" observable nodes (those with unobserved ancestors).
    np : list of int
        Modified parent bitstrings with step 1 already applied.
    not_dec_nodes : int
        Bitstring of observable nodes that are NOT tricky.
    downstream : list of int
        downstream[X] = bitstring of observable nodes reachable from X
        through unobserved paths.
    iobs : list of Triplet
        Observable conditional independences for this GDAG.

    Returns
    -------
    bool
        True if this strategy proves C = I.
    """
    cdef int targ, targbit, calc, consider, x, xind, ipar, ind, i, ibit
    s_np = np[:]
    cdef int already = 0

    # Step 2: process tricky nodes in the given order
    for i in substrat:
        targ = dec_nodes[i]
        targbit = 1 << targ
        calc = strat[i]

        s_np[targ] &= not_dec_nodes | already  # Step 2(a)
        for j in bitsof(downstream[calc] & ~already & ~targbit):
            if s_np[targ] & ~s_np[j] == 0:
                s_np[j] |= targbit  # Step 2(b)
        already |= targbit

    # Step 3 is implicit: we ignore unobserved nodes and check if
    # the standard generating set of CI relations are all observable
    nondesc = [obs & ~(1 << x) for x in range(n)]
    for i in bitsof(obs):
        ibit = 1 << i
        consider = s_np[i]
        while consider:
            x = consider & ~(consider - 1)
            consider &= ~x
            xind = getindex(x)
            consider |= s_np[xind]
            nondesc[xind] &= ~ibit

    for i in bitsof(obs):
        ipar = s_np[i]
        ind = nondesc[i] & ~ipar
        if ind and Triplet(1 << i, ind, ipar) not in iobs:
            return False

    return True


def isclassical(int n, par, int obs):
    """Determine if the sufficient condition proves C = I for a GDAG.

    Searches over all possible orderings and root node assignments
    to find a strategy that proves the causal and informational cones
    are equal.

    Parameters
    ----------
    n : int
        Number of nodes.
    par : list of int
        par[i] is a bitstring of parents of node i.
    obs : int
        Bitstring of observable nodes.

    Returns
    -------
    bool
        True if C = I is proven by the sufficient condition.
    """
    idag = dag_indeps(par)
    cdag = closure(idag)
    iobs = observable_indeps(cdag, obs)

    cdef int i, ibit, u_roots, ipar, i_is_obs, consider
    cdef int x, xind, xpar, xpar_u

    # Identify "tricky" nodes and their possible root nodes
    np = list(par)
    dec_nodes = []
    dec_options = []
    downstream = [0 for x in xrange(n)]
    not_dec_nodes = 0

    for i in xrange(n):
        ibit = 1 << i
        u_roots = 0
        ipar = par[i]
        i_is_obs = ibit & obs

        # Trace chains of unobserved parents to find root unobserved nodes
        consider = ipar & ~obs
        while consider:
            x = consider & ~(consider - 1)
            xind = getindex(x)
            xpar = par[xind]
            xpar_u = xpar & ~obs
            consider &= ~x
            consider |= xpar_u

            if i_is_obs:
                downstream[xind] |= ibit
            if xpar_u == 0:
                u_roots |= x
            # Step 1: inherit observed parents of unobserved ancestors
            np[i] |= xpar & obs

        if i_is_obs:
            if u_roots:
                dec_nodes.append(i)
                dec_options.append(bitsof(u_roots))
            else:
                not_dec_nodes |= ibit

    # If no tricky nodes exist, C = I trivially
    if not dec_nodes:
        return True

    # Search over all orderings and root assignments
    substrats = list(itertools.permutations(xrange(len(dec_nodes))))
    for strat in itertools.product(*dec_options):
        for substrat in substrats:
            if trystrat(n, obs, strat, substrat, dec_nodes, np,
                    not_dec_nodes, downstream, iobs):
                return True

    return False


# ---------------------------------------------------------------------------
# Conditional independence helpers
# ---------------------------------------------------------------------------

def implies(implicants, implicand):
    """Check if a CI relation follows from a set of known relations.

    Parameters
    ----------
    implicants : iterable of Triplet
        Known CI relations (the dominating set).
    implicand : Triplet
        The CI relation to check.

    Returns
    -------
    bool
        True if `implicand` is dominated by some element of `implicants`.
    """
    for have in implicants:
        if implicand < have:
            return True
    return False


def observable_indeps(gen, int obs):
    """Extract all CI relations that only mention observable nodes.

    Parameters
    ----------
    gen : iterable of Triplet
        A dominating set of CI relations.
    obs : int
        Bitstring of observable nodes.

    Returns
    -------
    list of Triplet
        All CI relations over subsets of `obs` that follow from `gen`.
    """
    res = []
    cdef int i, j, k
    for i in nonemptysubsetsof(obs):
        for j in nonemptysubsetsof(obs & ~i):
            for k in subsetsof(obs & ~i & ~j):
                ijk = Triplet(i, j, k)
                if implies(gen, ijk):
                    res.append(ijk)
    return res


def dag_indeps(par):
    """Compute the standard generating set of CI relations for a DAG.

    For each node, generates the relation: node is independent of its
    non-descendants given its parents.

    Parameters
    ----------
    par : list of int
        par[i] is a bitstring giving the parents of node i.
        Parents are assumed to have lower indices than their children.

    Returns
    -------
    list of Triplet
        The generating set of CI relations.
    """
    strat = []
    for i in xrange(len(par)):
        C = par[i]
        if (1 << i) - 1 & ~C:
            strat.append(Triplet(1 << i, (1 << i) - 1 & ~C, C))
    return strat


# ---------------------------------------------------------------------------
# Isomorphism and reducibility checks
# ---------------------------------------------------------------------------

cdef inline int applyperm(perm, int x):
    """Apply the permutation `perm` to the bitstring `x`."""
    cdef int y = 0, i, j
    for i, j in enumerate(perm):
        if ((1 << j) & x):
            y |= (1 << i)
    return y


cdef inline bint donethis(int n, par, int obs, done):
    """Check if a GDAG isomorphic to (n, par, obs) is already in `done`."""
    cdef int new, old, oldbit, newbit, newobs, newnode, oldnode
    newpartemplate = [0 for newnode in xrange(n)]
    for i in itertools.permutations(xrange(n)):
        newpar = newpartemplate[:]
        newobs = 0
        for new, old in enumerate(i):
            oldbit = 1 << old
            newbit = 1 << new
            for newnode, oldnode in enumerate(i):
                if oldbit & par[oldnode]:
                    newpar[newnode] |= newbit
            if oldbit & obs:
                newobs |= newbit
        if (tuple(newpar), newobs) in done:
            return True
    return False


def irreducible(n, par, obs):
    """Check if a GDAG passes initial reducibility checks.

    Returns False if the GDAG can be reduced to a smaller one where either:
    (a) C and I are unchanged, or
    (b) the sufficient condition already fails for the smaller GDAG.

    See Appendix D of arXiv:1405.2572 for details.

    Parameters
    ----------
    n : int
        Number of nodes.
    par : list of int
        Parent bitstrings.
    obs : int
        Observable node bitstring.

    Returns
    -------
    bool
        True if the GDAG is irreducible (worth investigating further).
    """
    # D.1.4: Making an observable node trivial
    for i in bitsof(obs):
        noti = ~(1 << i)
        thispar = [x & noti for x in par]
        thispar[i] = 0
        if not isclassical(n, thispar, obs):
            return False

    # D.1.5: Removing edges to nodes with all-observable parents
    all_p_obs = 0
    for i in bitsof(obs):
        if par[i] & ~obs == 0:
            all_p_obs |= (1 << i)

    thispar = list(par)
    for i in bitsof(all_p_obs):
        for j in propersubsetsof(par[i]):
            thispar[i] = j
            if not isclassical(n, thispar, obs):
                return False
        thispar[i] = par[i]

    # D.2.1: Unobserved parent with single child (channel composition)
    for i in xrange(n):
        for j in bitsof(par[i] & ~obs):
            jbit = 1 << j
            if any([(jbit & parents and node != i) for
                    node, parents in enumerate(par)]):
                continue
            return False

    # D.2.2: Parentless unobserved node with two children
    u_nodes = ((1 << n) - 1) & ~obs
    for i in bitsof(u_nodes):
        if par[i]:
            continue
        ibit = 1 << i
        children = [j for j in xrange(n) if (par[j] & ibit)]
        if len(children) != 2:
            continue
        for j in children:
            if (1 << j) & obs and par[j] == ibit:
                return False

    # D.1.6: Unobserved node subsumed by another
    for i in bitsof(u_nodes):
        ibit = 1 << i
        for j in bitsof(u_nodes):
            if i == j:
                continue
            if par[i] & ~par[j]:
                continue
            jbit = 1 << j
            kidsok = True
            for k in xrange(n):
                if k != j and par[k] & ibit and not par[k] & jbit:
                    kidsok = False
                    continue
            if kidsok:
                return False

    return True


# ---------------------------------------------------------------------------
# Enumeration interface
# ---------------------------------------------------------------------------

def trydag(args):
    """Return args if the GDAG is irreducibly interesting, else None."""
    if not isclassical(*args) and irreducible(*args):
        return args


def trydag_count(args):
    """Check if the sufficient condition proves C = I for this GDAG."""
    return isclassical(*args)


def find_candidates(int n, bint irrcheck):
    """Find all non-isomorphic GDAGs with n nodes worth investigating.

    Parameters
    ----------
    n : int
        Number of nodes.
    irrcheck : bool
        If True, apply initial reducibility filters.

    Returns
    -------
    set of tuples
        Each element is (n, par, obs) for a candidate GDAG.
    """
    cdef int numbits = n * (n - 1) // 2
    cdef int everything = (1 << n) - 1
    done = set()
    cdef int maxi = 1 << numbits
    cdef int i, j, ignore, mask, childless = 0
    cdef int connectedA, oldconnectedA, ipar, obs
    trythese = set()

    for i in xrange(maxi):
        par = []
        for j in xrange(n):
            ignore = j * (j - 1) // 2
            mask = (1 << j) - 1
            par.append((i >> ignore) & mask)
        par = tuple(par)

        if irrcheck:
            childless = everything
            for i in par:
                childless &= ~i

            # D.1.1: Skip disconnected DAGs
            connectedA = 1
            oldconnectedA = 0
            while connectedA != oldconnectedA:
                oldconnectedA = connectedA
                for i, ipar in enumerate(par):
                    if ipar & connectedA:
                        connectedA |= ipar | (1 << i)
            if connectedA != everything:
                continue

        for obs in xrange(1 << n):
            if irrcheck:
                # D.1.2: Skip childless unobserved nodes
                if childless & ~obs:
                    continue
                # D.1.3: Skip unobserved nodes with single unobserved parent
                if any([par[i] & (par[i] - 1) == 0 and par[i] & ~obs for
                        i in bitsof(everything & ~obs)]):
                    continue

            if donethis(n, par, obs, done):
                continue
            done.add((par, obs))
            trythese.add((n, par, obs))

    return trythese


def enumdags(int n, int numprocesses):
    """Enumerate all irreducibly interesting GDAGs of size n.

    Parameters
    ----------
    n : int
        Number of nodes.
    numprocesses : int
        Number of parallel processes (currently unused; runs sequentially).

    Yields
    ------
    list
        [par_list, obs] for each interesting GDAG, where par_list is
        a list of parent bitstrings and obs is the observable bitstring.
    """
    trythese = find_candidates(n, True)
    res = map(trydag, trythese)
    for x in res:
        if x is not None:
            (n, par, obs) = x
            interesting = [[x for x in par], obs]
            yield interesting


def countdags(int n, int numprocesses):
    """Count total and interesting GDAGs of size n.

    Parameters
    ----------
    n : int
        Number of nodes.
    numprocesses : int
        Number of parallel processes (currently unused).
    """
    trythese = find_candidates(n, False)
    print(n, len(trythese))
