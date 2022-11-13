# -*- coding: utf-8 -*-
r"""
The methods for the class ``FGSubgroup_of_modular`` use a number of ancillary functions. Here are functions which
relate to counting and randomly generating finitely generated subgroups of the modular group.

The first group of functions is used in the random generation of finitely generated subgroups of the modular group of a given size, as in [BNW2021]_

We have the functions

- ``number_of_tau_2_structures(n)``, counting the number of tau_2 structures of size up to `n`

- ``number_of_tau_3_structures(n)``, counting the number of tau_3 structures of size up to `n`

- ``number_of_permutative_tau_3_structures(n)``, counting the number of permutative tau_3 structures of size up to `n`

- ``number_of_loop_free_tau_2_structures(n)``, counting the number of loop-free tau_2 structures of size up to `n`

- ``number_of_loop_free_tau_3_structures(n)``, counting the number of loop-free tau_3 structures of size up to `n`

- ``number_of_connected_labeled_loop_free_structures(n)``, counting the pairs of labeled tau_2 and tau_3 loop-free
        structures of size up to `n`, which together form a connected graph

- ``bivariate_number_of_loop_free_tau_3_structures``, counting the loop-free tau_3 structures of size up to `n`,
    graded by the number of their isolated `b`-edges

- ``tildegzero``, counting the pairs of loop-free tau_2 and tau_3 structures of size up to `n`, graded by the number
    of their isolated `b`-edges

- ``gzero``, counting the pairs of loop-free tau_2 and tau_3 structures of size up to `n` which form a connected
    graph, graded by the number of their isolated `b`-edges

- ``g_with_pointed_isolated_b_edge``, counting the pairs of loop-free tau_2 and tau_3 structures of size up to `n`
    which form a connected graph, with a pointed isolated `b`-edge

- ``g_with_single_a_loop``, counting the connected pairs of tau_2 and tau_3 structures of size up to `n` with a 
    single `a`-loop

- ``g_with_single_loop``, counting the connected pairs of tau_2 and tau_3 structures of size up to `n` with a 
    single loop


AUTHOR:

- Pascal WEIL, CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr> (2022-02-03): initial version

"""

#from sage.combinat.words.word import Word
#from sage.graphs.digraph import DiGraph
#from sage.graphs.graph import Graph

# from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
# from stallings_graphs.about_words import is_valid_Word, rank, translate_alphabetic_Word_to_numeric, alphabetic_inverse

################################################
# Counting as per paper [BNW2021]_ 
################################################

def bivariate_EGS_of_tau_2_structures(nmax):
    r"""
    Returns the coefficients of the exponential generating functions of tau_2 structures of size 
    up to `nmax`. The term ``tau_2 structure`` refers to [BNW2021]_.
    
    `nmax` is expected to be a positive integer.
    
    INPUT:

    - ``nmax`` -- integer
    
    OUTPUT:

    - List of lists of objects of type ``QQ``
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import bivariate_EGS_of_tau_2_structures
        sage: bivariate_EGS_of_tau_2_structures(5)
        [[1, 0, 0],
         [0, 1, 0, 0],
         [1/2, 0, 1/2, 0, 0],
         [0, 1/2, 0, 1/6, 0, 0],
         [1/8, 0, 1/4, 0, 1/24, 0, 0],
         [0, 1/8, 0, 1/12, 0, 1/120, 0, 0]]
        
    """
    from sage.all import QQ
    T2 = [[QQ(0) for _ in range(n+3)] for n in range(nmax+1)]
    T2[0][0] = QQ(1); T2[1][1] = QQ(1); T2[2][0] = QQ(1/2); T2[2][2] = QQ(1/2)
    for n in range(3,nmax+1):
        T2[n][0] = T2[n - 2][0] / n
        for ell in range(1,n + 1):
            T2[n][ell] = (T2[n - 1][ell - 1] + T2[n - 2][ell]) / n
    return T2


def trivariate_EGS_of_tau_3_structures(nmax):
    r"""
    Returns the coefficients of the exponential generating functions of tau_3 structures of size 
    up to `nmax`. The term ``tau_3 structure`` refers to [BNW2021]_.
    
    `nmax` is expected to be a positive integer.
    
    INPUT:

    - ``nmax`` -- integer
    
    OUTPUT:

    - List of lists of lists of objects of type ``QQ``
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import trivariate_EGS_of_tau_3_structures
        sage: trivariate_EGS_of_tau_3_structures(5)
        [[[1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
         [[0, 0, 0, 0, 0],
          [1, 0, 0, 0, 0],
          [0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0]],
         [[0, 1, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0],
          [1/2, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0]],
         [[1/3, 0, 0, 0, 0, 0, 0],
          [0, 1, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0],
          [1/6, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0]],
         [[0, 0, 1/2, 0, 0, 0, 0, 0],
          [1/3, 0, 0, 0, 0, 0, 0, 0],
          [0, 1/2, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0, 0],
          [1/24, 0, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0, 0],
          [0, 0, 0, 0, 0, 0, 0, 0]]]        
    """
    from sage.all import QQ
    T3 = [[[QQ(0) for k in range(n+4)] for ell in range(n+4)] for n in range(nmax)]
    T3[0][0][0] = QQ(1); T3[1][1][0] = QQ(1)
    T3[2][0][1] = QQ(1); T3[2][2][0] = QQ(1/2)
    T3[3][0][0] = QQ(1/3); T3[3][1][1] = QQ(1); T3[3][3][0] = QQ(1/6)
    for n in range(4,nmax):
        T3[n][0][0] = T3[n - 3][0][0] / n
        for k in range(1,n + 1):
            T3[n][0][k] = (2 * T3[n - 2][0][k - 1] + T3[n - 3][0][k]) / n
        for ell in range(1,n + 1):
            T3[n][ell][0] = (T3[n - 1][ell - 1][0] + T3[n - 3][ell][0]) / n
            for k in range(1,n + 1):
                T3[n][ell][k] = (T3[n - 1][ell - 1][k] + (2 * T3[n - 2][ell][k - 1]) + T3[n - 3][ell][k]) / n
    return T3

def number_of_tau_2_structures(n):
    r"""
    Returns the list of numbers of tau_2 structures of size 0, 1, up to `n`. By convention,
    there is 1 such structure of size 0. The term ``tau_2 structure`` refers to [BNW2021]_.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_tau_2_structures
        sage: number_of_tau_2_structures(6)
        [1, 1, 2, 4, 10, 26, 76]
        
    """
    if n == 1:
        return [1,1]
    if n == 2:
        return [1,1,2]
    # now n >= 3
    L = [1,1,2]
    for t in range(3, n + 1):
        L.append(L[-1] + (t - 1)*L[-2])
    return L

def number_of_tau_3_structures(n):
    r"""
    Returns the list of numbers of tau_3 structures of size 0, 1, up to `n`. By convention,
    there is 1 such structure of size 0. The term ``tau_3 structure`` refers to [BNW2021]_.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_tau_3_structures
        sage: number_of_tau_3_structures(6)
        [1, 1, 3, 9, 33, 141, 651]
    """
    if n == 1:
        return [1,1]
    if n == 2:
        return [1,1,3]
    if n == 3:
        return [1,1,3,9]
    # now n >=4
    L = [1,1,3,9]
    for t in range(4, n + 1):
        L.append(L[-1] + 2*(t - 1)*L[-2] + (t - 1)*(t - 2)*L[-3])
    return L


def number_of_permutative_tau_3_structures(n):
    r"""
    Returns the list of numbers of permutative tau_3 structures of size 0, 1, up to `n`. By convention,
    there is 1 such structure of size 0. The term ``tau_3 structure`` refers to [BNW2021]_.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_permutative_tau_3_structures
        sage: number_of_permutative_tau_3_structures(6)
        [1, 1, 1, 3, 9, 21, 81]
        
    """
    if n == 1:
        return [1,1]
    if n == 2:
        return [1,1,1]
    if n == 3:
        return [1,1,1,3]
    # now n >= 4
    L = [1,1,1,3]
    for t in range(4, n + 1):
        L.append(L[-1] + (t - 1)*(t - 2)*L[-3])
    return L

def number_of_loop_free_tau_2_structures(n):
    r"""
    Returns the list of numbers of loop-free tau_2 structures of size 0, 1, up to `n`. By convention,
    there is 1 such structure of size 0. The term ``tau_2 structure`` refers to [BNW2021]_.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_loop_free_tau_2_structures
        sage: number_of_loop_free_tau_2_structures(6)
        [1, 0, 1, 0, 3, 0, 15]
        
    """
    if n == 0:
        return [1]
    if n == 1:
        return [1,0]
    if n == 2:
        return [1,0,1]
    # now n >= 3
    L = [1,0,1,0]
    from sage.misc.functional import is_odd
    for t in range(4, n + 1):
        if is_odd(t):
            L.append(0)
        else:
            L.append((t - 1) * L[-2])
    return L

def number_of_loop_free_tau_3_structures(n):
    r"""
    Returns the list of numbers of loop-free tau_3 structures of size 0, 1, up to `n`. By convention,
    there is 1 such structure of size 0. The term ``tau_3 structure`` refers to [BNW2021]_.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_loop_free_tau_3_structures
        sage: number_of_loop_free_tau_3_structures(6)
        [1, 0, 2, 2, 12, 40, 160]
        
    """
    if n == 0:
        return [1]
    if n == 1:
        return [1,0]
    if n == 2:
        return [1,0,2]
    # now n >= 3
    L = [1,0,2,2]
    for t in range(4, n + 1):
        L.append(2*(t - 1)*L[-2] + (t - 1)*(t - 2)*L[-3])
    return L

# now we need a function number_of_labeled_free_subgroups !!
def number_of_connected_labeled_loop_free_structures(n):
    r"""
    Returns the list of numbers of connected labeled loop-free structures of size 0, 1, up to `n`.
    By convention, there is 1 such structure of size 0. The term ``loop-free structure`` refers
    to [BNW2021]_. It is a labeled structure, the union of a loop-free tau_2 structure and a
    loop-free tau_3 structure which together form a connected graph.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import number_of_connected_labeled_loop_free_structures
        sage: number_of_connected_labeled_loop_free_structures(13)
        [1, 0, 2, 0, 24, 0, 1560, 0, 282240, 0, 84188160, 0, 36883123200, 0]
        
    """
    tildeg = []
    g = []
    from stallings_graphs.modular_statistics import number_of_loop_free_tau_2_structures
    from stallings_graphs.modular_statistics import number_of_loop_free_tau_3_structures
    tau2 = number_of_loop_free_tau_2_structures(n)
    tau3 = number_of_loop_free_tau_3_structures(n)
    from sage.functions.other import binomial
    for i in range(n+1): # 0 to n
        tildeg.append(tau2[i] * tau3[i])
        newentry = tildeg[i]
        for m in range(1,i): # 1 to i-1
            newentry = newentry - binomial(i-1,m-1) * g[m] * tildeg[i-m]
        g.append(newentry)
    return g

def bivariate_number_of_loop_free_tau_3_structures(n):
    r"""
    Returns the list of lists of numbers of loop-free tau_3 structures of size 0, 1, up to `n`,
    graded by the number k of their isolated `b`-edges. The integer `k` is at most `n`. This is
    with reference to [BNW2021]_. By convention, there is 1 such structure of size 0.
    
   `n` is expected to be a non-negative integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of lists of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import bivariate_number_of_loop_free_tau_3_structures
        sage: bivariate_number_of_loop_free_tau_3_structures(6)
        [[1],
         [0, 0],
         [0, 2, 0],
         [2, 0, 0, 0],
         [0, 0, 12, 0, 0],
         [0, 40, 0, 0, 0, 0],
         [40, 0, 0, 120, 0, 0, 0]]
        
    """
    if n == 0:
        return[[1]]
    if n == 1:
        return[[1],[0,0]]
    # now n >= 2
    L = [[1],[0,0],[0,2,0]]
    from sage.misc.functional import is_odd
    for i in range(3,n+1):
        if i%3 == 0:
            Li = [(i-1)*(i-2)*L[i-3][0]]
        else:
            Li = [0]
        for j in range(1,i-2):
            Li.append(2*(i-1)*L[i-2][j-1] + (i-1)*(i-2)*L[i-3][j])
        # for j == i-2,i-1,i
        Li = Li + [2*(i-1)*L[i-2][i-3],0,0]
        L.append(Li)    
    return L

def tildegzero(n):
    r"""
    Returns the list of lists of numbers of pairs of a tau_2 and a tau_3 structure of size 0, 1,
    up to `n`, both loop-free, graded by the number k of their isolated `b`-edges. This is with
    reference to [BNW2021]_. By convention, there is 1 such structure of size 0.
    
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of lists of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import tildegzero
        sage: tildegzero(6)
        [[1],
         [0, 0],
         [0, 2, 0],
         [0, 0, 0, 0],
         [0, 0, 36, 0, 0],
         [0, 0, 0, 0, 0, 0],
         [600, 0, 0, 1800, 0, 0, 0]]
        
    """
    from stallings_graphs.modular_statistics import number_of_loop_free_tau_2_structures
    from stallings_graphs.modular_statistics import bivariate_number_of_loop_free_tau_3_structures
    tau2Zero = number_of_loop_free_tau_2_structures(n)
    tau3ZeroGraded = bivariate_number_of_loop_free_tau_3_structures(n) 
    L = []
    for i in range(n+1):
        Li = []
        for j in range(i+1):
            Li.append(tau2Zero[i] * tau3ZeroGraded[i][j])
        L.append(Li)
    return L
 
def gzero(n):
    r"""
    Returns the list of lists of numbers of pairs of a tau_2 and a tau_3 structure of size 0, 1,
    up to `n`, both loop-free, that form a connected structure, graded by the number k of their isolated
    `b`-edges. This is with reference to [BNW2021]_. By convention, there is 1 such structure of size 0.
        
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of lists of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import gzero
        sage: gzero(8)
        [[1],
         [0, 0],
         [0, 2, 0],
         [0, 0, 0, 0],
         [0, 0, 24, 0, 0],
         [0, 0, 0, 0, 0, 0],
         [600, 0, 0, 960, 0, 0, 0],
         [0, 0, 0, 0, 0, 0, 0, 0],
         [0, 201600, 0, 0, 80640, 0, 0, 0, 0]]
        
    """
    from stallings_graphs.modular_statistics import tildegzero
    tildeg = tildegzero(n)
    g = []
    from sage.functions.other import binomial
    for i in range(n+1):
        gi = []
        for j in range(i+1):
            gij = tildeg[i][j]
            for m in range(1,i):
                gijm  = 0
                for ell in range(j+1):
                    if ell <= m and ell >= j + m - i:
                        gijm = gijm + (g[m][ell] * tildeg[i - m][j - ell])
                gij = gij - binomial(i - 1, m - 1) * gijm
            gi.append(gij)
        g.append(gi)
    return g


def g_with_pointed_isolated_b_edge(n):
    r"""
    Returns the list of numbers of pairs consisting of a pair of a tau_2 and a tau_3 structure
    of size 0, 1, up to `n`, both loop-free, that form a connected structure, and an
    isolated `b`-edge in that structure. This is with reference to [BNW2021]_.
        
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import g_with_pointed_isolated_b_edge
        sage: g_with_pointed_isolated_b_edge(8)
        [0, 0, 2, 0, 48, 0, 2880, 0, 524160]
        
    """
    from stallings_graphs.modular_statistics import gzero
    g = gzero(n)
    gv = []
    for i in range(n+1):
        gi = 0
        for j in range(i+1):
            gi = gi + j * g[i][j]
        gv.append(gi)
    return gv


def g_with_single_a_loop(n):
    r"""
    Returns the list of numbers of pairs consisting of a pair of a tau_2 and a tau_3 structure
    of size 0, 1, up to `n`, that form a connected structure, and have a single `a`-loop.
    This is with reference to [BNW2021]_.
        
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import g_with_single_a_loop
        sage: g_with_single_a_loop(8)
        [0, 0, 0, 6, 0, 480, 0, 60480, 0]
        
    """
    
    if n == 0:
        return [0]
    L = [0,0]
    if n == 1:
        return L
    from stallings_graphs.modular_statistics import g_with_pointed_isolated_b_edge
    gv = g_with_pointed_isolated_b_edge(n)
    for i in range(2,n+1):
        L.append(i * gv[i-1] + 2 * i * (i - 1) * L[i - 2]) 
    return L

def g_with_single_loop(n):
    r"""
    Returns the list of numbers of pairs consisting of a pair of a tau_2 and a tau_3 structure
    of size 0, 1, up to `n`, that form a connected structure, and have a single `a`-loop.
    This is with reference to [BNW2021]_.
        
    `n` is expected to be a positive integer.
    
    INPUT:

    - ``n`` -- integer
    
    OUTPUT:

    - List of integers
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_statistics import g_with_single_loop
        sage: g_with_single_loop(8)
        [0, 0, 0, 6, 24, 480, 2880, 60480, 483840]
        
    """
    
    if n == 0:
        return [0]
    if n == 1:
        return [0,0]
    L = [0,0,0]
    if n == 2:
        return L
    from stallings_graphs.modular_statistics import g_with_single_a_loop
    ga = g_with_single_a_loop(n)
    for i in range(3,n+1):
        L.append(ga[i] + i * ga[i - 1]) 
    return L


# Now needed: number_of_labeled_1_loop_subgroups and number_of_labeled_free_subgroups
