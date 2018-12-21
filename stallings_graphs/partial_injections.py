# -*- coding: utf-8 -*-
r"""
Partial injections

Intended to be partial injections maps on a finite set of the form [0..n-1]

A PartialInjection is specified by its list_of_images, a list of length n, whose entries are either elements of range(n) without any repetition, or None.


Methods implemented:
size -- the length of list_of_images
domain size -- the number of entries different from None
inverse_partial_injection
is_permutation
orbit_decomposition

random_instance

Two ancillary functions are also defined in this file:
is_valid_partial_injection -- decides whether a list will specify a proper PartialInjection (used in __init__)
number_of_partial_injections_list -- used for random generation


AUTHOR:

- Pascal WEIL (2018-11-26): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>


EXAMPLES::

    sage: from stallings_graphs import PartialInjection
    sage: L = [0,3,None,2,4,None,5,1]
    sage: p = PartialInjection(L)
    sage: p
    A partial injection of size 8, whose domain has size 6
    
    ::
    
    sage: pinj = PartialInjection.random_instance(10)
    sage: pinj # random
    A partial injection of size 10, whose domain has size 7
    
"""

from sage.structure.sage_object import SageObject
from sage.rings.integer_ring import ZZ
from sage.misc.prandom import shuffle, randint
from sage.misc.cachefunc import cached_function
from random import randrange
import itertools

class PartialInjection(SageObject):
    r"""
    A PartialInjection is described by a list of length n, whose entries are either elements of
    range(n) without any repetition, or None.
    
    The integer n is seen as the size of the PartialInjection

    A PartialInjection is created by giving the list which represents it -- or by
    giving a random instance.
    
    EXAMPLES ::
        
        sage: from stallings_graphs import PartialInjection
        sage: L = [0,3,None,2,4,None]
        sage: p = PartialInjection(L)
        sage: p
        A partial injection of size 6, whose domain has size 4
        
        ::
        
        sage: PartialInjection.random_instance(1000)   # random
        A partial injection of size 1000, whose domain has size 969

    
    """

    def __init__(self, list_of_images, check=False):
        r"""
        Creates a PartialInjection by specifying the list of images of [0..n-1].
        
        This list must indeed represent a partial injection: its entries are either
        elements of [0..n-1], without any repetition, or None. This property is verified
        in __init__ if check=True.
        
        The empty list is acceptable: it represents the (unique) map from the empty
        set into itself.
    
        EXAMPLES::
            
            sage: from stallings_graphs import PartialInjection
            sage: L = [0,3,None,2,4,None]
            sage: p = PartialInjection(L)
            sage: p
            A partial injection of size 6, whose domain has size 4
            
            ::
            
            sage: L = []
            sage: p = PartialInjection(L)
            sage: p
            A partial injection of size 0, whose domain has size 0
            
        """

        if check == True:
            if not isinstance(list_of_images, list):
                raise TypeError('list_of_images(={}) must be of type list'.format(list_of_images))
            if not is_valid_partial_injection(list_of_images):
                raise ValueError('list_of_images(={}) does not represent a partial injection from [0..{}] into itself'.format(list_of_images, len(list_of_images) - 1))
#                
        self._list_of_images = list_of_images
            

    
    def __repr__(self):
        r"""
        Describes a PartialInjection by giving its size, and the size of its domain (that is:
        the number of entries different from None).
        
        EXAMPLES::
        
            sage: from stallings_graphs import PartialInjection
            sage: L = [0,3,None,2,4,None]
            sage: p = PartialInjection(L)
            sage: p
            A partial injection of size 6, whose domain has size 4
            
        """

        return 'A partial injection of size {}, whose domain has size {}'.format(self.size(), self.domain_size())
    
    
    def __eq__(self, other):
        r"""
        decides whether two PartialInjections are equal, that is,
        when their list_of_images are equal.

        EXAMPLES ::
            
            sage: from stallings_graphs import PartialInjection
            sage: p1 = PartialInjection([1,2,None,4,5,3])
            sage: p2 = PartialInjection([0,3,4,None,None,None])
            sage: p1 == p2
            False
            
            ::
            
            sage: p1 = PartialInjection([])
            sage: p2 = PartialInjection([None])
            sage: p1 == p2
            False

            ::
            
            sage: p1 = PartialInjection([None])
            sage: p2 = PartialInjection([None,None])
            sage: p1 == p2
            False


        """
        b = isinstance(other, PartialInjection)
        if not b:
            print 'the second argument is not a PartialInjection'
            return False
        else:
            b = (self._list_of_images == other._list_of_images)
            return b


    def size(self):
        r"""
        Computes the size of a PartialInjection. It is the length of the list that
        representes the PartialInjection.
    
    
        EXAMPLES::
            sage: from stallings_graphs import PartialInjection
            sage: L = [0,3,None,2,4,None]
            sage: p = PartialInjection(L)
            sage: p.size()
            6
            
        """
        return len(self._list_of_images)
    
    
    def domain_size(self):
        r"""
        Computes the size of the domain of a partial injection. It is len(p) minus
        the number of 'None'.
    
    
        EXAMPLES::
            sage: from stallings_graphs import PartialInjection
            sage: L = [0,3,None,2,4,None]
            sage: p = PartialInjection(L)
            sage: p.domain_size()
            4
            
        """
        p = self._list_of_images
        return len(p) - p.count(None)
    

    def inverse_partial_injection(self):
        r"""
        Computes the inverse of a partial injection.
    
        EXAMPLES::
            sage: from stallings_graphs import PartialInjection
            sage: p = PartialInjection([6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10])
            sage: q = p.inverse_partial_injection()
            sage: q._list_of_images
            [3, 9, 5, 7, None, 2, 0, 10, None, 8, 11, 4]
    
        """
        p = self._list_of_images
        q = [None for _ in range(len(p))]
        for i,j in enumerate(p):
            if j != None:
                q[j] = i
        return PartialInjection(q)
    

    def is_permutation(self):
        r"""
        Computes whether a partial injection is a permutation (its domain size is
        equal to its size).

        EXAMPLES::
        
            sage: from stallings_graphs import PartialInjection
            sage: p = PartialInjection([6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10])
            sage: p.is_permutation()
            False
            
            ::
    
            sage: p = PartialInjection([6, 4, 5, 0, 11, 2, 8, 3, 9, 1, 7, 10])
            sage: p.is_permutation()
            True
        
        """
        return self.size() == self.domain_size()
    
    def orbit_decomposition(self):
        r"""
        Decomposes a partial injection into its 'maximal orbits': a list of sequences
        and a list of cycles.
            
        EXAMPLES::
            
            sage: from stallings_graphs import PartialInjection
            sage: p = PartialInjection([6, None, 5, 0, 11, 2, None, 3, 9, 1, 7, 10])
            sage: p.orbit_decomposition()
            ([[8, 9, 1], [4, 11, 10, 7, 3, 0, 6]], [[2, 5]])
        
        """
        p = self._list_of_images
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

    @staticmethod
    def random_instance(size,statistics=False):
        r"""
        Returns a random partial injection on an set of `n` elements
        (namely 0, 1, ..., n-1), following the algorithm in BNW IJAC 2007
    
        EXAMPLES::
        
            sage: from stallings_graphs import PartialInjection
            sage: rand_inj = PartialInjection.random_instance(10)
            sage: rand_inj._list_of_images   # random
            [0, 4, 2, None, 3, 9, 7, 8, 6, None]
            
            ::
            
            sage: rand_inj = PartialInjection.random_instance(10)
            sage: rand_inj._list_of_images   # random
            [2, 4, 6, 0, 3, None, 9, 5, None, None]
        """
    # first: produce two lists, namely the list of sizes of cycle
    # components and the list of sizes of stick components
        n0 = size
        cycles = []
        sticks = []
        Inj = number_of_partial_injections_list(size + 1)
        while size > 0:
            # compute the size k of a component
            dice = randint(1,Inj[size])
            k = 1
            T = 1
            S = 2 * Inj[size - 1]
            while dice > S:
                T = T * (size - k)
                k = k + 1
                S = S + (k + 1) * T * Inj[size - k]
            new_dice = randrange(k + 1)
            if new_dice == k:
                cycles.append(k)
            else:
                sticks.append(k)
            size = size - k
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
            return PartialInjection(rand_inj)
    
def is_valid_partial_injection(L):
    r"""
    decides whether a list L represents a PartialInjection on range(len(L)):
    its entries are either 'None' or in range(len(L)) and none of the integer
    entries is repeated.
    
    This test is done also when a PartialInjection is defined: this function is
    intended to be used when one does not want to attempt to define a PartialInjection
    if the list is not valid.
    
    EXAMPLES::

        sage: from stallings_graphs.partial_injections import is_valid_partial_injection
        sage: L = [3,1,4,None,2]
        sage: is_valid_partial_injection(L)
        True
        
        ::
        
        sage: L = [3,1,5,None,None,1]
        sage: is_valid_partial_injection(L)
        False     
        
        ::
        
        sage: from stallings_graphs import PartialInjection
        sage: pinj = PartialInjection.random_instance(20)
        sage: is_valid_partial_injection(pinj._list_of_images)
        True

    """
    q = L[:]
    n = len(q)
#    q = [p[i] for i in range(len(p))]
    q.sort()
    return all((i < n) and (0 <= i) for i in q if not(i == None)) and all((q[i] == None) or not (q[i] == q[i+1]) for i in range(n-1))
        
@cached_function
def number_of_partial_injections_list(n):
    r"""
    outputs the list of the numbers of partial injections on 0, 1, 2,..., n-1
    elements, according to the algorithm in BNW IJAC 2007.
    
    EXAMPLES::
    
        sage: from stallings_graphs.partial_injections import number_of_partial_injections_list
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

    


