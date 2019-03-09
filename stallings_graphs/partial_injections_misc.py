# -*- coding: utf-8 -*-
r"""
Methods used by the class PartialInjection.

Contains
- is_valid_partial_injection, to check whether a list represents a valid partial injection.
- number_of_partial_injections_list, to compute the number of partial injections of a given size
(used in random generation of partial injections).

EXAMPLES::

    sage: from stallings_graphs.about_words import random_reduced_word
    sage: L = [random_reduced_word(10,2) for _ in range(6)]
    sage: from stallings_graphs.about_automata import bouquet
    sage: from stallings_graphs.about_folding import NT_fold
    sage: G = bouquet(L)
    sage: GG = NT_fold(G)
    sage: GG   # random
    Looped multi-digraph on 43 vertices


AUTHOR:

- Pascal WEIL (2018-06-09): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>

"""

from sage.rings.integer_ring import ZZ
from sage.misc.cachefunc import cached_function

def is_valid_partial_injection(L):
    r"""
    Return whether a list represents a PartialInjection.
    
    `L` is expected to be a list. `L` defines a PartialInjection if the entries of `L` are
    either ``None`` or in range(len(L)), and if none of the integer entries is repeated.
    
    INPUT:

        - ``L`` -- List

    OUTPUT:

        - a boolean
        
    EXAMPLES::

        sage: from stallings_graphs.partial_injections_misc import is_valid_partial_injection
        sage: L = [3,1,4,None,2]
        sage: is_valid_partial_injection(L)
        True
        
        ::
        
        sage: L = [3,1,5,None,None,1]
        sage: is_valid_partial_injection(L)
        False 
        
    .. WARNING::
    
        This test is performed when a PartialInjection is defined. As a stand-alone function,
        this is intended to be used when one does not want to attempt to define a
        PartialInjection if the list is not valid.
    
    """
    q = L[:]
    n = len(q)
#    q = [p[i] for i in range(len(p))]
    q.sort()
    return all((i < n) and (0 <= i) for i in q if not(i == None)) and all((q[i] == None) or not (q[i] == q[i+1]) for i in range(n-1))
        
@cached_function
def number_of_partial_injections_list(n):
    r"""
    Return the list of the numbers of partial injections on 0, 1, 2,..., n-1.
    
    The input integer is expected to be positive. A ValueError is raised otherwise.
    The computation is performed by the algorithm described in [BNW2008] F. Bassino,
    C. Nicaud, P. Weil. Random generation of finitely generated subgroups of a free
    group, International Journal of Algebra and Computation 18 (2008) 1-31. 
    
    INPUT:

        - ``n`` -- integer

    OUTPUT:

        - a List of length `n`
        
    EXAMPLES::
    
        sage: from stallings_graphs.partial_injections_misc import number_of_partial_injections_list
        sage: number_of_partial_injections_list(7)
        [1, 2, 7, 34, 209, 1546, 13327]
    
    ALGORITHM:
    
        The algorithm implements a recurrence relation described in [BNW2008] F. Bassino,
        C. Nicaud, P. Weil. Random generation of finitely generated subgroups of a free
        group, International Journal of Algebra and Computation 18 (2008) 1-31.
        
    """
    
    if n == 0:
        raise ValueError("the argument must be greater than 0")
    elif n == 1:
        P = [ZZ(1)]
    elif n == 2:
        P = [ZZ(1),ZZ(2)]
    else:
        P = [ZZ(1),ZZ(2)]
        for t in range(2, n):
            P.append(2 * t * P[-1] - (t - 1)**2 * P[-2])
    return P




