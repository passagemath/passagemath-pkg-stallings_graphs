# -*- coding: utf-8 -*-
r"""
The methods for the class ``FGSubgroup_of_modular`` use a number of ancillary functions. Here are functions which
relate to counting and randomly generating finitely generated subgroups of the modular group.

The first group of functions is used in the random generation of finitely generated subgroups of the modular group of a given size, as in [BNW2021]_

We have the functions

- ``number_of_tau_2_structures(n)``, counting the number of tau_2 structures of size up to `n`

- ``number_of_tau_3_structures(n)``, counting the number of tau_3 structures of size up to `n`

- ``number_of_permutative_tau_3_structures(n)``, counting the number of permutative tau_3 structures of size up to `n`

- ``number_of_loop_free_tau_3_structures(n)``, counting the number of loop-free tau_3 structures of size up to `n`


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
    if n == 1:
        return [1,0]
    if n == 2:
        return [1,0,2]
    if n == 3:
        return [1,0,2,2]
    # now n >= 4
    L = [1,0,2,2]
    for t in range(4, n + 1):
        L.append(2*(t - 1)*L[-2] + (t - 1)*(t - 2)*L[-3])
    return L






