# -*- coding: utf-8 -*-
r"""
The methods for the class ``FGSubgroup_of_modular`` use a number of ancillary functions.

We have the functions

- ``is_valid_for_modular``, to check whether a list of two objects of type ``PartialInjection`` determine a subgroup
of the modular group.


AUTHOR:

- Pascal WEIL, CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr> (2020-11-19): initial version

"""

from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection

def is_valid_for_modular(L,verbose=False):
    r"""
    Check whether a list ``L`` determines a subgroup of the modular group: it must be a list of two objects of
    type ``PartialInjection``, of the same size, with ``L[0]`` an involution on its domain, and ``L[1]`` such that
    if `h` maps to `i` and `i` maps to `j`, then `j` maps to `h`; together, they must determine a connected graph;
    finally, every vertex, except maybe vertex 0, must have degree at least 2.
        
    INPUT:
    
    - L -- List
    
    OUTPUT:
    
    - ``True``, unless an error is raised.
    
    
    EXAMPLES ::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
        sage: from stallings_graphs.modular_misc import is_valid_for_modular
        sage: L0 = PartialInjection([3, 8, 9, 0, 4, 7, None, 5, 1, 2, 11, 10])
        sage: L1 = PartialInjection([6, 3, None, 11, None, 10, 9, 4, None, 0, None, 1])
        sage: is_valid_for_modular([L0,L1])
        True

    ::    
        sage: L0 = PartialInjection([7, 6, 2, 4, 3, 9, 1, 0, 10, 5, 8, None])
        sage: L1 = PartialInjection([1, 6, 5, 4, None, None, 0, 8, 9, 7, None, None])
        sage: is_valid_for_modular([L0,L1])
        False      
                
    """
    check = True
    if len(L) != 2 or not (isinstance(L[0], PartialInjection) and isinstance(L[1], PartialInjection)):
        if verbose:
            print('the input must be a list of two PartialInjections')
        check = False
    L0 = L[0]._list_of_images
    L1 = L[1]._list_of_images
    n = len(L0)
    if len(L1) != n:
        if verbose:
            print('both partial injections must have the same length')
        check = False
    for h in range(n):
        if L0[h] and L0[L0[h]] != h:
            if verbose:
                print('problem with the first partial injections on input', h)
            check = False
        if L1[h] and L1[L1[h]] and L1[L1[L1[h]]] != h:
            if verbose:
                print('problem with the second partial injections on input', h)
            check = False
    if check:
        H = FinitelyGeneratedSubgroup(L)
        check = H.is_valid()
    return check



