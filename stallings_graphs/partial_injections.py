# -*- coding: utf-8 -*-
r"""
Partial injections


To be further developed.

AUTHOR:

- Pascal WEIL (2018): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>


EXAMPLES::

    sage: import FinitelyGeneratedSubgroup as FGS
    sage: FGS.random_partial_injection(10)    # random
    [None, None, 8, 5, None, None, 6, None, 3, 0]
    
::

    sage: from FinitelyGeneratedSubgroup import random_partial_injection
    sage: random_partial_injection(10)    # random
    [2, None, 6, None, 7, 9, 1, None, None, 4]


TODO:

 - Creer une classe PartialInjection

"""

from sage.rings.integer_ring import ZZ
from sage.misc.prandom import shuffle, randint
from sage.misc.cachefunc import cached_function
from random import randrange
import itertools


def is_valid_partial_injection(p):
    r"""
    decides whether a list p is a partial injection on range(len(p)):
    its entries are either 'None' or in range(len(p)) and none of the integer
    entries is repeated
    
    EXAMPLES::

        sage: from FinitelyGeneratedSubgroup.partial_injections import is_valid_partial_injection
        sage: p = [3,1,4,None,2]
        sage: is_valid_partial_injection(p)
        True
        sage: p = [3,1,5,None,None,1]
        sage: is_valid_partial_injection(p)
        False     

    """
    q = [p[i] for i in range(len(p))]
    q.sort()
    return all((i < len(p)) and (0 <= i) for i in p if not(i == None)) and all((q[i] == None) or not (q[i] == q[i+1]) for i in xrange(len(q)-1))
        
def domain_size(p):
    r"""
    Computes the size of the domain of a partial injection. It is len(p) minus
    the number of 'None'.


    EXAMPLES::
        sage: from FinitelyGeneratedSubgroup.partial_injections import domain_size
        sage: p = [6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10]
        sage: domain_size(p)
        10
        
    """
    s = len(p)
    for i in range(len(p)):
        if p[i] == None:
            s = s - 1
    return s

def inverse_partial_injection(p):
    r"""
    Computes the inverse of a partial injection.

    EXAMPLES::
        sage: from FinitelyGeneratedSubgroup.partial_injections import inverse_partial_injection
        sage: p = [6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10]
        sage: inverse_partial_injection(p)
        [3, 9, 5, 7, None, 2, 0, 10, None, 8, 11, 4]

    """
    q = [None for _ in range(len(p))]
    for i,j in enumerate(p):
        if j != None:
            q[j] = i
    return q

    

def is_permutation(p):
    r"""
    Computes whether a partial injection is a permutation (its domain size is len(p)).

        
    EXAMPLES::
    
        sage: from FinitelyGeneratedSubgroup.partial_injections import is_permutation
        sage: p = [6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10]
        sage: is_permutation(p)
        False

        sage: p = [6, 4, 5, 0, 11, 2, 8, 3, 9, 1, 7, 10]
        sage: is_permutation(p)
        True
        
    """
    return domain_size(p) == len(p)

def orbit_decomposition(p):
    r"""
    Decomposes a partial injection into its 'maximal orbits': a list of sequences
    and a list of cycles.

        
    EXAMPLES::
    
        sage: from FinitelyGeneratedSubgroup.partial_injections import orbit_decomposition
        sage: p = [6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10]
        sage: orbit_decomposition(p)
        ([[8, 9, 1], [4, 11, 10, 7, 3, 0, 6]], [[2, 5]])
    
    """
    sequence_list = []
    cycle_list = []
    d = {}
    deja_vus = set()
    for i in range(len(p)):
        if not (i in deja_vus):
            d[i] = [i]
            deja_vus.add(i)
            j = p[i]
            while (j != None) and not (j in d.keys()):
                d[i].append(j)
                deja_vus.add(j)
                j = p[j]
            if j == i:
                cycle_list.append(d[i])
                del d[i]
            else:
                if j in d.keys():
                    d[i].extend(d[j])
                    del d[j]
    sequence_list = [d[i] for i in d.keys()]
    return sequence_list, cycle_list


@cached_function
def number_of_partial_injections_list(n):
    r"""
    outputs the list of the numbers of partial injections on 0, 1, 2,..., n-1
    elements, according to the algorithm in BNW IJAC 2007.
    
    EXAMPLES::
    
        sage: from FinitelyGeneratedSubgroup.partial_injections import number_of_partial_injections_list
        sage: number_of_partial_injections_list(7)
        [1, 2, 7, 34, 209, 1546, 13327]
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

    

def random_partial_injection(n, statistics=False):
    r"""
    Returns a random partial injection on an set of `n` elements
    (namely 0, 1, ..., n-1), following the algorithm in BNW IJAC 2007
    
    EXAMPLES::
    
        sage: from FinitelyGeneratedSubgroup.partial_injections import random_partial_injection
        sage: rand_inj = random_partial_injection(10)
        sage: rand_inj   # random
        [None, 6, None, 5, None, 4, 1, None, 3, None]
        
        sage: rand_inj = random_partial_injection(10)
        sage: rand_inj    # random
        [2, 0, 6, None, 7, 5, 1, 3, None, 4]
    """
# first: produce two lists, namely the list of sizes of cycle
# components and the list of sizes of stick components
    n0 = n
    cycles = []
    sticks = []
    Inj = number_of_partial_injections_list(n + 1)
    while n > 0:
        # compute the size k of a component
        dice = randint(1,Inj[n])
        k = 1
        T = 1
        S = 2 * Inj[n - 1]
        while dice > S:
            T = T * (n - k)
            k = k + 1
            S = S + (k + 1) * T * Inj[n - k]
        new_dice = randrange(k + 1)
        if new_dice == k:
            cycles.append(k)
        else:
            sticks.append(k)
        n = n - k
# when the while loop is over, we have two lists: the sizes of cycle components and the sizes of stick components.
    
# Now turn the lists of sizes of cycles and sticks to a scheme of a permutation
    schema_of_rand_inj = []
    it = itertools.count(0)
    b = next(it)
    for a in cycles:
        for _ in range(a-1):
            schema_of_rand_inj.append(next(it))
        schema_of_rand_inj.append(b)
        b = next(it)
    for a in sticks:
        for _ in range(a-1):
            schema_of_rand_inj.append(next(it))
        schema_of_rand_inj.append(None)
        b = next(it)

# Finally, randomly label the places in this partial injection
    R = range(n0)
    shuffle(R)
    rand_inj = [0 for _ in range(n0)]
    for i,a in enumerate(schema_of_rand_inj):
        if a is None:
            rand_inj[R[i]] = None
        else:
            rand_inj[R[i]] = R[a]
    if statistics:
        return len(sticks), rand_inj
    else:
        return rand_inj

