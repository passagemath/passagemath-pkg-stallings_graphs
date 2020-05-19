# -*- coding: utf-8 -*-
r"""
The methods for the class ``FinitelyGeneratedSubgroup`` use a number of ancillary functions.
These are the functions which deal with free factors: determining whether a subgroup is a
free factor of the ambient group of another subgroup, deciding primitivity of a word, computing the
lattice of algebraic extensions of a subgroup.

We have functions to:

- ``SilvaWeil_free_factor_of_ambient``: to decide whether a given subgroup is a free factor of
the ambient group and, possibly give a basis of its complement

- ``SilvaWeil_free_factor_of``: to decide whether a given subgroup is a free factor of another and,
possibly, give a basis of its complement

The algorithm implemented in ``SilvaWeil_free_factor_of_ambient`` and ``SilvaWeil_free_factor_of``
is from [P. Silva, P. Weil. On an algorithm to decide whether a free group is a free factor of
another, Theoretical Informatics and Applications 42 (2008) 395-414]. The worst-case complexity
is polynomial in the size of the subgroups considered but exponential in the rank difference
between them.

EXAMPLES::

    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: from stallings_graphs.about_free_factors import SilvaWeil_free_factor_of_ambient, SilvaWeil_free_factor_of
    sage: L1 = ['ac','bacd','ed']
    sage: H1 = FinitelyGeneratedSubgroup.from_generators(L1, alphabet_type='abc')
    sage: SilvaWeil_free_factor_of_ambient(H1, maxletter = 0, complement = True)
    (True, [word: 2,1,-5, word: -2])
    
    ::
    
    sage: LH = [[-3,1,-2,-1,-1,-3,2,2,3], [-3,-1,-1,3,1,1,-3,-1,3,1,3,3], [-3,1,3,-1,-1,-3,1,1,1,3,-1,-1], [1,1,-3,1,3,1,1,-3,-1,3]]
    sage: LK = [[1,1,2,-1,3], [1,1,3,-1], [-3,1,3,-1,-1], [-3,1,1,3], [-3,2,3], [1,3,3]]
    sage: H = FinitelyGeneratedSubgroup.from_generators(LH, alphabet_type='123')
    sage: K = FinitelyGeneratedSubgroup.from_generators(LK, alphabet_type='123')
    sage: SilvaWeil_free_factor_of(H, K, complement = True)
    (False, 'the 1st argument is not a free factor of the second')

    ::

    sage: LH = [[3,1,-2,-1,-1,-3,2,2,3], [-3,-1,-1,3,1,1,-3,-1,3,1,3,3], [-3,1,3,-1,-1,-3,1,1,1,3,-1,-1], [1,1,-3,1,3,1,1,-3,-1,3]]
    sage: LK = [[1,1,2,-1,3], [1,1,3,-1], [-3,1,3,-1,-1], [-3,1,1,3], [-3,2,3], [1,3,3]]
    sage: H = FinitelyGeneratedSubgroup.from_generators(LH, alphabet_type='123')
    sage: K = FinitelyGeneratedSubgroup.from_generators(LK, alphabet_type='123')
    sage: SilvaWeil_free_factor_of(H, K, complement = True)
    (False, '1st argument not contained in 2nd')

    ::

    sage: H = FinitelyGeneratedSubgroup.from_generators(['bba','bAbaB'], alphabet_type='abc')
    sage: K = FinitelyGeneratedSubgroup.from_generators(['a', 'bb', 'bAbaB'], alphabet_type='abc')
    sage: SilvaWeil_free_factor_of(H, K, complement = True)
    (True, [word: -2,-2])



AUTHOR:

- Pascal WEIL (2020-05-11): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>

"""

from sage.combinat.words.word import Word
from stallings_graphs import FinitelyGeneratedSubgroup
from stallings_graphs.about_words import rank, positive_alphabetic_content, group_inverse
from stallings_graphs.about_bases import spanning_tree_and_paths, basis_interpreter
from stallings_graphs.about_TC_morphisms import FGendomorphism, image_of_Word_by_endomorphism
                

def SilvaWeil_free_factor_of_ambient(H, maxletter = 0, complement = True):
    r"""
    If ``complement`` is set to ``False``, returns whether `H`is a free factor of the ambient
    free group (a boolean). If ``complement`` is set to ``True``, returns a pair of a boolean
    as above, and a string explaining why `H` is not a free factor, or a basis for a complement
    of `H` if `H` is a free factor (in numerical form). In that case, the ambient free group
    is understood to be of rank the maximal letter occurring in `H` if ``maxletter`` is set
    to 0, of rank ``maxletter`` otherwise.
    
    ``H`` is expected to be a ``FinitelyGeneratedSubgroup``; ``maxletter`` is expected to be a
    non-negative integer, equal to 0 or greater than or equal to the maximal letter occurring in
    ``H``; ``complement`` is expected to be a Boolean.
    
    INPUT:

    - ``H`` -- ``FinitelyGeneratedSubgroup``
    - ``maxletter`` -- integer
    - ``complement`` -- boolean

    OUTPUT: 

    - a boolean if ``complement`` is set to ``False``, and a pair consisting of a boolean and
    either a string or a list of ``Words`` in numerical form otherwise
    
    ALGORITHM:
    
        The algorithm implemented is from [P. Silva, P. Weil. On an algorithm to decide whether
        a free group is a free factor of another, Theoretical Informatics and Applications 42
        (2008) 395-414]. Be aware that the worst-case complexity is polynomial in the size of `H`
        but exponential in the rank difference between `H` and the ambient group.

    EXAMPLES::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_free_factors import SilvaWeil_free_factor_of_ambient
        sage: L1 = ['ac','bacd','ed']
        sage: H1 = FinitelyGeneratedSubgroup.from_generators(L1, alphabet_type='abc')
        sage: SilvaWeil_free_factor_of_ambient(H1, maxletter = 0, complement = True)
        (True, [word: 2,1,-5, word: -2])
        
        ::
        
        sage: L2 = ['acac','bacd','ed']
        sage: H2 = FinitelyGeneratedSubgroup.from_generators(L2, alphabet_type='abc')
        sage: SilvaWeil_free_factor_of_ambient(H2, maxletter = 0, complement = True)
        (False, 'the 1st argument is not a free factor of the second')
        
        ::
        
        sage: H = FinitelyGeneratedSubgroup.from_generators(['A','d'], alphabet_type='abc')
        sage: SilvaWeil_free_factor_of_ambient(H, complement = True)
        (True, [word: 2, word: 3])
                
    """
    original_graph = H.stallings_graph()
    original_basis = H.basis(alphabet_type = '123')
    if maxletter > 0:
        deficit = set(range(1,maxletter + 1))
    else:
        maxrank = max([rank(x) for x in original_basis])
        deficit = set(range(1,maxrank + 1))
    for x in original_basis:
        deficit = deficit.difference(positive_alphabetic_content(x))
    #
    if H.stallings_graph_size() == 1:
        if complement == True:
            return (True,[Word([x]) for x in deficit])
        else:
            return True
    # now H has size at least 2        
    if H.rank() >= H.ambient_group_rank():
        if complement == True:
            return (False,'the 1st argument has too large a rank')
        else:
            return False
    # now H has size at least 2 and rank of H < rank of the ambient group
    current_list = [(original_graph,[])]
    while current_list:
        (G,B) = current_list[-1]
        temporary_list = []
        still_good = True
        T,L,D = spanning_tree_and_paths(G)
        for p in G.vertices():
            for q in G.vertices():
                if still_good and q > p:
                    w = D[p]+group_inverse(D[q])
                    newgens = original_basis + B + [w]
                    newH = FinitelyGeneratedSubgroup.from_generators(newgens,alphabet_type = '123')
                    if newH.rank() == len(G.edges()) - len(G.vertices()) + 2:
                        if newH.stallings_graph_size() == 1:
                            if complement:
                                return (True,B+[w]+[Word([x]) for x in deficit])
                            else:
                                return True
                        # now newH has size at least 2
                        newG = newH.stallings_graph()
                        temporary_list.append((newG,w))
                    else:
                        still_good = False
        current_list = current_list[:-1]
        if still_good:
            current_list = current_list + [(newG,B + [w]) for (newG,w) in temporary_list]
    if complement:
        return (False,'the 1st argument is not a free factor of the second')
    else:
        return False

def SilvaWeil_free_factor_of(H, K, complement = True):
    r"""
    If ``complement`` is set to ``False``, returns whether `H`is a free factor of ``K``
    (a boolean). If ``complement`` is set to ``True``, returns a pair of a boolean
    as above, and a string explaining why `H` is not a free factor, or a basis for a complement
    of `H` in `K` (in numerical form) if `H` is a free factor.
    
    ``H`` and ``K`` are expected to be of type ``FinitelyGeneratedSubgroup``; ``complement``
    is expected to be a Boolean.
    
    INPUT:

    - ``H`` -- ``FinitelyGeneratedSubgroup``
    - ``K`` -- ``FinitelyGeneratedSubgroup``
    - ``complement`` -- boolean

    OUTPUT: 

    - a boolean if ``complement`` is set to ``False``, and a pair consisting of a boolean and
    either a string or a list of ``Words`` in numerical form otherwise
    
    ALGORITHM:
    
        The algorithm implemented is from [P. Silva, P. Weil. On an algorithm to decide whether
        a free group is a free factor of another, Theoretical Informatics and Applications 42
        (2008) 395-414]. Be aware that the worst-case complexity is polynomial in the size of `H`
        and `K` but exponential in the rank difference between `H` and `K`.

    EXAMPLES::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_free_factors import SilvaWeil_free_factor_of
        sage: LH = [[2,-3,1,3,2,3,-2,-1,2,-3,-1], [3,1,1,1,-3,-1], [1,3,-2,-1,2,-1,2], [3,2,3,-1,2,-1]]
        sage: LK = [[2,-3], [1,1], [1,3,-2,1,2,-3,-1], [3,2], [3,1,-3,-1], [1,3,2,-1], [1,3,3,-1], [1,3,1,-3]]
        sage: H = FinitelyGeneratedSubgroup.from_generators(LH, alphabet_type='123')
        sage: K = FinitelyGeneratedSubgroup.from_generators(LK, alphabet_type='123')
        sage: SilvaWeil_free_factor_of(H, K, complement = True)
        (True, [word: 3,2,3,1,2,-1, word: 32, word: 3,1,3,-1, word: 11])
        
        ::
        
        sage: SilvaWeil_free_factor_of(H, K, complement = False)
        True
        
        ::
        
        sage: LH = [[-3,1,-2,-1,-1,-3,2,2,3], [-3,-1,-1,3,1,1,-3,-1,3,1,3,3], [-3,1,3,-1,-1,-3,1,1,1,3,-1,-1], [1,1,-3,1,3,1,1,-3,-1,3]]
        sage: LK = [[1,1,2,-1,3], [1,1,3,-1], [-3,1,3,-1,-1], [-3,1,1,3], [-3,2,3], [1,3,3]]
        sage: H = FinitelyGeneratedSubgroup.from_generators(LH, alphabet_type='123')
        sage: K = FinitelyGeneratedSubgroup.from_generators(LK, alphabet_type='123')
        sage: SilvaWeil_free_factor_of(H, K, complement = True)
        (False, 'the 1st argument is not a free factor of the second')
        
        ::
        
        sage: SilvaWeil_free_factor_of(H, K, complement = False)
        False
        
        ::
        
        sage: LH = [[3,1,-2,-1,-1,-3,2,2,3], [-3,-1,-1,3,1,1,-3,-1,3,1,3,3], [-3,1,3,-1,-1,-3,1,1,1,3,-1,-1], [1,1,-3,1,3,1,1,-3,-1,3]]
        sage: LK = [[1,1,2,-1,3], [1,1,3,-1], [-3,1,3,-1,-1], [-3,1,1,3], [-3,2,3], [1,3,3]]
        sage: H = FinitelyGeneratedSubgroup.from_generators(LH, alphabet_type='123')
        sage: K = FinitelyGeneratedSubgroup.from_generators(LK, alphabet_type='123')
        sage: SilvaWeil_free_factor_of(H, K, complement = True)
        (False, '1st argument not contained in 2nd')
        
        ::
        
        sage: SilvaWeil_free_factor_of(H, K, complement = False)
        False
        
        ::
        
        sage: H = FinitelyGeneratedSubgroup.from_generators(['bba','bAbaB'], alphabet_type='abc')
        sage: K = FinitelyGeneratedSubgroup.from_generators(['a', 'bb', 'bAbaB'], alphabet_type='abc')
        sage: SilvaWeil_free_factor_of(H, K, complement = True)
        (True, [word: -2,-2])
        
        ::
        
        sage: SilvaWeil_free_factor_of(H, K, complement = False)
        True
        
        ::
        
        sage: H = FinitelyGeneratedSubgroup.from_generators(['a','B'], alphabet_type='abc')
        sage: K = FinitelyGeneratedSubgroup.from_generators(['a','b','d'], alphabet_type='abc')
        sage: SilvaWeil_free_factor_of(H, K, complement = True)
        (True, [word: 4])
        
        ::
        
        sage: SilvaWeil_free_factor_of(H, K, complement = False)
        True

        
    """
    basisK = K.basis(alphabet_type = '123')
    rK = len(basisK)
    basisH = H.basis(alphabet_type = '123')
    if all(K.contains_element(x) for x in basisH):
        translatedbasisH = basis_interpreter(basisH, basisK, alphabet_type = '123')
        translatedH = FinitelyGeneratedSubgroup.from_generators(translatedbasisH,alphabet_type = '123')
        (valeur,base) = SilvaWeil_free_factor_of_ambient(translatedH, maxletter = rK, complement = complement)
        if complement == True:
            if valeur == True:
                phi = FGendomorphism(basisK, alphabet_type = '123')
                translatedbase = [image_of_Word_by_endomorphism(phi, w, alphabet_type='123') for w in base]
                return (True,translatedbase)
            else:
                return (valeur,base)
        else:
            return valeur
    else:
        if complement == True:
            return(False,'1st argument not contained in 2nd')
        else:
            return False      
