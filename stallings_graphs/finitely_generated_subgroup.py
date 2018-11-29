# -*- coding: utf-8 -*-
r"""
Finitely generated subgroups

Intended to be subgroups of finite rank free groups

To be further developed.

AUTHOR:

- Pascal WEIL (2018-04-26): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>


EXAMPLES::

    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: gens = ['ab','ba']
    sage: G = FinitelyGeneratedSubgroup.from_generators(gens, alphabet_type='abc')
    sage: G
    A subgroup of the free group of rank 2, whose Stallings graph has 3 vertices

    sage: gens = [[1,2,5,-1,-2,2,1],[-1,-2,2,3],[1,2,3]]
    sage: G = FinitelyGeneratedSubgroup.from_generators(gens)
    sage: G
    A subgroup of the free group of rank 5, whose Stallings graph has 3 vertices

    sage: from stallings_graphs.about_words import random_reduced_word, bouquet
    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: L = [random_reduced_word(100,2) for _ in range(10)]
    sage: G = bouquet(L)
    sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
    sage: H    # random
    A subgroup of the free group of rank 2, whose Stallings graph has 965 vertices
    
    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: H = FinitelyGeneratedSubgroup.random_instance(880)
    sage: H
    A subgroup of the free group of rank 2, whose Stallings graph has 880 vertices

"""
from sage.structure.sage_object import SageObject
from sage.rings.integer_ring import ZZ
# from sage.probability.probability_distribution import GeneralDiscreteDistribution
# from sage.misc.prandom import shuffle, sample, randint
from sage.graphs.digraph import DiGraph
# from sage.functions.other import binomial, factorial
from sage.misc.cachefunc import cached_function
# from random import randrange
from sage.misc.latex import LatexExpr
# import itertools

from partial_injections import *
from about_words import *
# remplacer * par le nom des fonctions utilisées





class FinitelyGeneratedSubgroup(SageObject):
    r"""
    The representation of a finitely generated subgroup is by means
    of the partial injections (one per letter) which define its Stallings graph.
    (The Stallings graph of a subgroup is a uniquely defined finite directed graph,
    whose edges are labeled by positive letters, rooted in a designated
    vertex, subject to three conditions: connected, reduced (no two edges
    with the same label share the same initial (resp. terminal) vertex),
    and every vertex has valency 2 (in the underlying non-directed graph),
    except possibly for the root (aka base vertex). That is: a tuple of
    partial injections.)


    ``FinitelyGeneratedSubgroup`` can be created from:
    
    - a list of partial injections on n elements (each partial injection
    is itself a length n list of elements of [n] union 'None')
    
    or

    - a list of words on a symmetrical alphabet: either a:z / A:Z (upper case
    is the inverse of lower case), so-called alphabet_type='abc' ; or 
    [-r..-1,1..r], so-called alphabet_type='123'
    
    or
    
    - a labeled DiGraph with vertex set [0..n-1] and edge labels in a positive alphabet
    (a:z if alphabet_type='abc' or [1..r] if alphabet_type='123')
    
    """

    def __init__(self, partial_injections):
        r"""
        Creates a FinitelyGeneratedSubgroup by specifying the list of partial_injections
        which determine its Stallings graph.
        
        These partial injections must be on the same base set of the form [0..n-1], and
        their graph of transitions must be connected, with every vertex except possibly 0
        of valency at least 2.
        
        The first property is verified in __init__, the other properties are not verified.
    
        EXAMPLES::
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[0,3,None,4,None,2],[None,2,3,None,1,0]]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 6 vertices
            
        """

        if not isinstance(partial_injections, list):
            raise TypeError('partial_injections(={}) must be of type list'.format(partial_injections))
        if (partial_injections and 
            any(len(partial_injections[0]) != len(p) for p in partial_injections)):
            raise ValueError('all partial injections must have the same length')
        self._partial_injections = partial_injections
    
    def __repr__(self):
        r"""
        Describes a FinitelyGeneratedSubgroup by giving the rank of the ambient free
        group and the size of the Stallings graph (ie the length of the partial injections).
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[0,3,None,4,None,2],[None,2,3,None,1,0]]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 6 vertices
            
        """

        return 'A subgroup of the free group of rank {}, whose Stallings graph has {} vertices'.format(self.ambient_group_rank(), self.stallings_graph_size())


    @staticmethod
    def random_instance(size, ambient_rank=2, verbose=False):
        r"""
        Produces a FinitelyGeneratedSubgroup from a tuple of 'ambient_rank' partial injections,
        each of size 'size'. It is a rejection algorithm: if the tuple does not provide a valid
        FinitelyGeneratedSubgroup, it is tossed and another tuple is drawn, uniformly at random.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup.random_instance(880)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 880 vertices
            
        """
        counter = 0
        while True:
            partial_injections = [random_partial_injection(size) for _ in range(ambient_rank)]
            H = FinitelyGeneratedSubgroup(partial_injections)
            counter +=1 
            if H.is_valid():
                if verbose:
                    print '{} tuple(s) of partial injections was(were) drawn'.format(counter)
                return H
            

    @staticmethod
    def from_digraph(G):
        r"""
        Assumes that G is a DiGraph with edge labels in [1..r]. 
        Returns the FinitelyGeneratedSubgroup whose Stallings graph is what
        results from folding G.
        
        EXAMPLES::
        
            sage: from stallings_graphs.about_words import random_reduced_word, bouquet
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [random_reduced_word(100,2) for _ in range(10)]
            sage: G = bouquet(L)
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H    # random
            A subgroup of the free group of rank 2, whose Stallings graph has 965 vertices
        
        """
        GG = NT_fold(G)
        partial_injections = DiGraph_to_partial_injections(GG)
        return FinitelyGeneratedSubgroup(partial_injections)
    

    @staticmethod
    def from_generators(generators, alphabet_type = '123'):
        r"""
        Assumes that generators is a list of Words, either numerical (on alphabet
        [1..r] and inverse letters [-r..-1]) or alphabetical (a:z / A:Z).
        Produces the subgroup generated by these words.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: gens = ['ab','ba']
            sage: G = FinitelyGeneratedSubgroup.from_generators(gens, alphabet_type='abc')
            sage: G
            A subgroup of the free group of rank 2, whose Stallings graph has 3 vertices
            sage: gens = [[1,2,5,-1,-2,2,1],[-1,-2,2,3],[1,2,3]]
            sage: G = FinitelyGeneratedSubgroup.from_generators(gens)
            sage: G
            A subgroup of the free group of rank 5, whose Stallings graph has 3 vertices
        """
        
        if alphabet_type == 'abc':
            gens = [translate_alphabetic_Word_to_numeric(w) for w in generators]
        elif alphabet_type == '123':
            gens = generators
        else:
            raise ValueError('last argument must be "abc" or "123" (default)')
        reduced_gens = [free_group_reduction(w) for w in gens]
        G = bouquet(reduced_gens)
        return FinitelyGeneratedSubgroup.from_digraph(G)


    def stallings_graph(self):
        r"""
        returns the Stallings (di)graph of the subgroup (the base vertex is 0 by convention).
        The edge labels are of the form [1,...,r]
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: G = H.stallings_graph()

        """
        edges = []
        for i,p in enumerate(self._partial_injections):
            edges.extend([(j,image_j,i + 1) for (j,image_j) in enumerate(p)
                                        if not image_j is None])
        G = DiGraph([range(self.stallings_graph_size()), edges], format='vertices_and_edges', loops=True, multiedges=True)
        return G
    
    def ambient_group_rank(self):
        r"""
        returns the rank of the ambient free group, that is, the number of partial
        injections defining self.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H.ambient_group_rank()
            2

        """
        return len(self._partial_injections)
    
    def stallings_graph_size(self):
        r"""
        returns the size (number of vertices) of the Stallings graph
        of the subgroup -- that is, the length of each of the partial
        injections defining self.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H.stallings_graph_size()
            6

        """
        return len(self._partial_injections[0])   
    
    def rank(self):
        r"""
        returns the rank of the FinitelyGeneratedSubgroup, which is
        equal to 'edges' - 'vertices' + 1. 'vertices' is stallings_graph_size
        and 'edges' is the sum of the domain sizes of the partial injections.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H.rank()
            3
        
        """
        number_of_edges = 0
        for p in self._partial_injections:
            number_of_edges = number_of_edges + domain_size(p)
        rank = number_of_edges - self.stallings_graph_size() + 1
        return rank
    
    def is_valid(self, verbose=False):
        r"""
        returns True or False depending on whether the input indeed defines a
        subgroup:
        partial_injections must consist of partial injections, the graph they define
        must be connected, and all the vertices apart from the base vertex
        (vertex #0) must have degree at least 2.
        
        Note that the definition of FinitelyGeneratedSubgroup already checks that the
        partial injections all have the same length (the size of the Stallings
        graph).
        
        In verbose mode, indications are given if the input is not valid, on
        the first reason why encountered: in order: not all elements of
        partial_injections are actually partial injections; the graph is not
        connected; some vertex other than 0 has degree less than 2.

        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H.is_valid()
            True
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,2,1,None,4,3]])
            sage: H.is_valid()
            False

        """
        
        b1 = all(is_valid_partial_injection(p) for p in self._partial_injections)
        if verbose:
            if not b1:
                print 'not all given partial injections are truly partial injections'
            else:
                print 'all given partial injections are okay'
        if b1:        
            G = self.stallings_graph()
            b1 = b1 and G.is_connected()
            if verbose:
                if not b1:
                    print 'the resulting graph is not connected'
                else:
                    print 'the graph is connected'
        if b1:
            b2 = True
            for v in G.vertices():
                if not(v == 0) and G.degree(v) < 2:
                    b2 = False
                    v_exceptional = v
            b1 = b1 and b2
            if verbose:
                if not b1:
                    print 'vertex {} has degree less than 2'.format(v_exceptional)
                else:
                    print 'all vertices other than the base vertex (#0) have degree at least 2'
        return b1
    
    
    def __eq__(self, other):
        r"""
        decides whether two finitely generated subgroups are equal:
        the two arguments must be FinitelyGeneratedSubgroup, 
        one checks first the rank of the ambient and the size,
        then whether there is a permutation of the vertices other than
        the base vertex (vertex 0) which maps each partial injection
        of one argument to the corresponding partial injection of the other.

        EXAMPLES ::
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H1 = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H2 = FinitelyGeneratedSubgroup([[1,2,None,5,3,4],[0,3,5,None,None,None]])
            sage: gens = ['baaaB','aabAB']
            sage: H3 = FinitelyGeneratedSubgroup.from_generators(gens, alphabet_type='abc')
            sage: othergens = ['b','aabaaBA','abaBAA']
            sage: H4 = FinitelyGeneratedSubgroup.from_generators(othergens, alphabet_type='abc')
            sage: H1 == H2
            True
            sage: H2 == H3
            False
            sage: H1 == H4
            True


        """
        b = isinstance(other, FinitelyGeneratedSubgroup)
        if not b:
            print 'the second argument is not a FinitelyGeneratedSubgroup'
            return False
        else:
            b = self.is_the_same_as(other)
            return b

    def is_the_same_as(self, other, certificate=False, verbose=False):
        r"""
        A subgroup actually corresponds to a FinitelyGeneratedSubgroup up to the
        labeling of the non-base vertices: conjugating the partial injections
        defining H by a permutation which fixes 0, yields the same subgroup.
        
        This is what is checked by this method.
        
        The algorithm here is long to code: first eliminate the most
        common and superficial reasons for not being the same: different sizes,
        different profiles of partial injections (ordered lists of lengths
        of sequences, resp. cycles, in the two subgroups. Then attempt to build a
        conjugating permutation (unique if it exists).
        
        This is experimentally much faster to run (on randomly generated subgroups
        constructed to be conjugated) than is_the_same_as2.
        
        In verbose mode: details are given as to why the subgroups are not the
        same, or if they are, which permutation fixing 0 maps one Stallings
        graph to the other.
        
        In certificate mode: if the subgroups are the same, the output is sigma,b
        where b is the boolean True and sigma is a conjugating permutation.
        
        EXAMPLES ::
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H1 = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H2 = FinitelyGeneratedSubgroup([[1,2,None,5,3,4],[0,3,5,None,None,None]])
            sage: H1.is_the_same_as(H2)
            True
            
        """

        # first eliminate basic reasons for not being identical subgroups
        b = isinstance(self, FinitelyGeneratedSubgroup) and isinstance(other, FinitelyGeneratedSubgroup)
        if verbose and not b:
            print 'one of the arguments is not a FinitelyGeneratedSubgroup'        
        if b:            
            b = (self.ambient_group_rank() == other.ambient_group_rank())
            if verbose and not b:
                print 'the ambient free groups of the arguments are different.'
        ambient_rank = self.ambient_group_rank()
        if b:            
            b = (self.stallings_graph_size() == other.stallings_graph_size())
            if verbose and not b:
                print 'the Stallings graphs of the subgroups have different sizes.'
        size = self.stallings_graph_size()
        
        # another common reason for not being identical subgroups: the partial
        # injections cannot be translated to one another because they have different
        # orbit profiles (lists of lengths of sequences and of cycles)       
        if b:
            s_list1 = [None for _ in range(ambient_rank)]
            c_list1 = [None for _ in range(ambient_rank)]
            s_list2 = [None for _ in range(ambient_rank)]
            c_list2 = [None for _ in range(ambient_rank)]
            for i in range(ambient_rank):
                s_list1[i],c_list1[i] = orbit_decomposition(self._partial_injections[i])
                s_list2[i],c_list2[i] = orbit_decomposition(other._partial_injections[i])

            c_lengths1 = [sorted([len(s) for s in c_list1[i]]) for i in range(ambient_rank)]
            s_lengths1 = [sorted([len(s) for s in s_list1[i]]) for i in range(ambient_rank)]
            c_lengths2 = [sorted([len(s) for s in c_list2[i]]) for i in range(ambient_rank)]
            s_lengths2 = [sorted([len(s) for s in s_list2[i]]) for i in range(ambient_rank)]

            b = (c_lengths1 == c_lengths2) and (s_lengths1 == s_lengths2)
            if verbose and not b:
                print 'the orbit profiles of the partial injections are different.'

        # now try to build a permutation sigma, fixing 0 (the base vertex),
        # which maps (conjugates) each partial injection of self to the
        # corresponding partial injection of other
        
        # first locate every point in the orbit decompositions of the
        # partial injections of self and other.
        if b:
            type1 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            type2 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            orbit1 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            orbit2 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            location1 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            location2 = [[None for _ in range(size)] for _ in range(ambient_rank)]
            for i in range(ambient_rank):
                for h in range(len(s_list1[i])):
                    for k in range(len(s_list1[i][h])):
                        type1[i][s_list1[i][h][k]] = 'seq'
                        orbit1[i][s_list1[i][h][k]] = h
                        location1[i][s_list1[i][h][k]] = k
                for h in range(len(c_list1[i])):
                    for k in range(len(c_list1[i][h])):
                        type1[i][c_list1[i][h][k]] = 'cyc'
                        orbit1[i][c_list1[i][h][k]] = h
                        location1[i][c_list1[i][h][k]] = k
            for i in range(ambient_rank):
                for h in range(len(s_list2[i])):
                    for k in range(len(s_list2[i][h])):
                        type2[i][s_list2[i][h][k]] = 'seq'
                        orbit2[i][s_list2[i][h][k]] = h
                        location2[i][s_list2[i][h][k]] = k
                for h in range(len(c_list2[i])):
                    for k in range(len(c_list2[i][h])):
                        type2[i][c_list2[i][h][k]] = 'cyc'
                        orbit2[i][c_list2[i][h][k]] = h
                        location2[i][c_list2[i][h][k]] = k

        # now attempt to construct the conjugation permutation (unique if
        # it exists): start with sigma[0] = 0, and then explore along the
        # orbits of 0 under the partial injections of self, to extend the
        # domain of sigma. Every new element of the domain of sigma is
        # added to new_domain, and elements of new_domain are popped one at
        # a time to explore their own orbits and further extend the domain.
        # Since the Stallings graphs of self and other are connected, this 
        # results in exploring all vertices and, either finding a contradiction
        # or constructing a permutation
        if b:
            sigma = [0]
            sigma.extend([None for _ in range(1,size)])
            new_domain = set()
            new_domain.add(0)
            while new_domain and b:        
                x = new_domain.pop()
                for i in range(ambient_rank):
                    if type1[i][x] == 'seq':
                        if type2[i][sigma[x]] == 'cyc':
                            b = False
                        elif len(s_list1[i][orbit1[i][x]]) != len(s_list2[i][orbit2[i][sigma[x]]]):
                            b = False
                        elif location1[i][x] != location2[i][sigma[x]]:
                            b = False                    
                        else:
                            for y in range(len(s_list1[i][orbit1[i][x]])):
                                if sigma[s_list1[i][orbit1[i][x]][y]] != None:
                                    if sigma[s_list1[i][orbit1[i][x]][y]] != s_list2[i][orbit2[i][sigma[x]]][y]:
                                        b = False
                                else:
                                    sigma[s_list1[i][orbit1[i][x]][y]] = s_list2[i][orbit2[i][sigma[x]]][y]
                                    new_domain.add(s_list1[i][orbit1[i][x]][y])
                                        
                    if type1[i][x] == 'cyc':
                        if type2[i][sigma[x]] == 'seq':
                            b = False
                        elif len(c_list1[i][orbit1[i][x]]) != len(c_list2[i][orbit2[i][sigma[x]]]):
                            b = False
                        else:
                            if location1[i][x] > location2[i][sigma[x]]:
                                cycle3 = [c_list2[i][orbit2[i][sigma[x]]][z] for z in range(location2[i][sigma[x]] - location1[i][x], len(c_list1[i][orbit1[i][x]]) + location2[i][sigma[x]] - location1[i][x])]
                            else:
                                cycle3 = [c_list2[i][orbit2[i][sigma[x]]][z] for z in range(location2[i][sigma[x]] - location1[i][x] - len(c_list1[i][orbit1[i][x]]), location2[i][sigma[x]] - location1[i][x])]
                            for y in range(len(c_list1[i][orbit1[i][x]])):
                                if sigma[c_list1[i][orbit1[i][x]][y]] != None:
                                    if sigma[c_list1[i][orbit1[i][x]][y]] != cycle3[y]:
                                        b = False
                                else:
                                    sigma[c_list1[i][orbit1[i][x]][y]] = cycle3[y]
                                    new_domain.add(c_list1[i][orbit1[i][x]][y])
                    
        if verbose:
            if b:
                print 'The permutation {} conjugates H1 to H2.'.format(sigma)
            else: 'Tried to find a conjugating permutation but there is none.'
        if certificate:
            return sigma,b
        else:
            return b

    def show_Stallings_graph(self,alphabet_type='abc',visu_tool='tikz'):
        r"""
        Shows the Stallings graph of G, with base vertex 0.
        The variable alphabet_type decides whether the edge labels appear
        as a_1,...,a_r (alphabet_type='123') or as a,b,c,...,z (alphabet_type='abc').
        The variable visu_tools takes value 'plot' or 'tikz'. It determines
        the visualization tool: either graph.plot (with a color coding
        for the base vertex) or Sébastien Labbé's TikzPicture method. 

        
        EXAMPLE ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H.show_Stallings_graph(alphabet_type='abc',visu_tool='plot')
            Graphics object consisting of 28 graphics primitives
        
        """
        G = self.stallings_graph()
        GG = prepare4visualization_graph(G,alphabet_type=alphabet_type,visu_tool=visu_tool)
        if visu_tool == 'plot':
            return show_rooted_graph(GG,0)
        elif visu_tool == 'tikz':
            from slabbe import TikzPicture
            return TikzPicture.from_graph(GG, merge_multiedges=False, edge_labels=True, color_by_label=False, prog='dot')


    def is_the_same_as2(self, other):
        r"""
        A subgroup actually corresponds to a FinitelyGeneratedSubgroup up to the
        labeling of the non-base vertices: conjugating the partial injections defining H
        by a permutation which fixes 0, yields the same subgroup.
        
        This is what is checked by this method.
        
        'is_isomorphic', applied to the Stallings graphs of self and other, yields
        a particular isomorphism sigma between the graphs (if they are indeed
        isomorphic).
        The set of all the isomorphisms between self and other is the set
        sigma.Aut(other). So we only need to verify that the orbit of
        sigma[0] under Aut(other) contains 0.
        
        This is quickly coded, but not very efficient.
        
        'is_the_same_as' is much faster
        
        EXAMPLE ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H1 = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: H2 = FinitelyGeneratedSubgroup([[1,2,None,5,3,4],[0,3,5,None,None,None]])
            sage: H1.is_the_same_as2(H2)
            True
            
        """
        reponse = False
        G1 = self.stallings_graph()
        G2 = other.stallings_graph()
        G1.is_isomorphic(G2, certificate=True, edge_labels=True)
        is_indeed, sigma = G1.is_isomorphic(G2, certificate=True, edge_labels=True)
        if is_indeed:
            orbits_of_Aut2 = G2.automorphism_group(edge_labels=True, return_group=False, orbits=True)
            if any(0 in orbits_of_Aut2[i] and sigma[0] in orbits_of_Aut2[i] 
                   for i in range(len(orbits_of_Aut2))):
                reponse = True
        return reponse            
        

    def relabeling(self, R):
        r"""
        Produces a new subgroup, obtained by relabeling the vertices of the 
        Stallings graph of self using the permutation R. (No verification is
        made that R is indeed a permutation.)
        
        It is the same subgroup if R fixes 0.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: H1 = FinitelyGeneratedSubgroup([[1,2,None,4,5,3],[0,3,4,None,None,None]])
            sage: R = [0,2,4,1,5,3]
            sage: H2 = H1.relabeling(R)
            sage: H2
            A subgroup of the free group of rank 2, whose Stallings graph has 6 vertices
            sage: H1 == H2
            True
            
        """

        size = self.stallings_graph_size()
        ambient_rank = self.ambient_group_rank()        
        pinj = [[None for _ in range(size)] for _ in range(ambient_rank)]
        for i in range(ambient_rank):
            for j in range(size):
                if self._partial_injections[i][j] != None:
                    pinj[i][R[j]] = R[self._partial_injections[i][j]]
        return FinitelyGeneratedSubgroup(pinj)
    

                    


    
    

    

