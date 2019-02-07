# -*- coding: utf-8 -*-
r"""
Finitely generated subgroups

Intended to be subgroups of finite rank free groups.

    Methods implemented in this file:
definition of a FinitelyGeneratedSubgroup from a list of generators (Words)
definition of a FinitelyGeneratedSubgroup from a DiGraph (by folding and pruning)
random instance
ambient_group_rank
stallings_graph_size
rank
stallings_graph
show_stallings_graph
eq
is_the_same_as -- used in eq
is_the_same_as2 -- alternative method, less efficient
is_valid -- checks the necessary properties of connectedness and trimness
basis
intersection
is_malnormal
image_of_word -- reading an input word in the Stallings graph of the subgroup
contains_element -- whether the subgroup contains a given Word w
contains_subgroup -- whether the subgroup contains a given subgroup
conjugated_by -- computes the conjugate of a subgroup by a given word
is_conjugated_to -- whether the subgroup is conjugated to a given subgroup



AUTHOR:

- Pascal WEIL (2018-04-26): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>


EXAMPLES::

    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: gens = ['ab','ba']
    sage: G = FinitelyGeneratedSubgroup.from_generators(gens, alphabet_type='abc')
    sage: G
    A subgroup of the free group of rank 2, whose Stallings graph has 3 vertices
    
    ::

    sage: gens = [[1,2,5,-1,-2,2,1],[-1,-2,2,3],[1,2,3]]
    sage: G = FinitelyGeneratedSubgroup.from_generators(gens)
    sage: G
    A subgroup of the free group of rank 5, whose Stallings graph has 3 vertices
    
    ::

    sage: from stallings_graphs.about_words import random_reduced_word, bouquet
    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: L = [random_reduced_word(100,2) for _ in range(10)]
    sage: G = bouquet(L)
    sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
    sage: H    # random
    A subgroup of the free group of rank 2, whose Stallings graph has 965 vertices
    
    ::
    
    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: H = FinitelyGeneratedSubgroup.random_instance(15)
    sage: H
    A subgroup of the free group of rank 2, whose Stallings graph has 15 vertices

"""
from sage.structure.sage_object import SageObject
# from sage.rings.integer_ring import ZZ
from sage.graphs.digraph import DiGraph
from sage.misc.cachefunc import cached_function
from sage.misc.latex import LatexExpr
#
from partial_injections import PartialInjection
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
    
    - a list of PartialInjections on n elements
    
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
        Creates a FinitelyGeneratedSubgroup by specifying the list of PartialInjections
        which determine its Stallings graph.
        
        These PartialInjections must have the same size (= be on the same base set of
        the form [0..n-1] (n >= 1), and their graph of transitions must be connected,
        with every vertex except possibly 0 of valency at least 2.
        
        The first property is verified in __init__, the other properties are not verified.
        
        An empty list yields the trivial subgroup in the rank 0 free group.
        A list of r PartialInjections of the form [None] yields the trivial subgroup
        in the rank r free group.
    
        EXAMPLES::
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [[0,3,None,4,None,2],[None,2,3,None,1,0]]
            sage: L = [PartialInjection(x) for x in L]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 6 vertices
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup([])
            sage: H
            A subgroup of the free group of rank 0, whose Stallings graph has 1 vertices
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup([PartialInjection([None]),PartialInjection([None])])
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 1 vertices
            
        """

        if not isinstance(partial_injections, list):
            raise TypeError('partial_injections(={}) must be of type list'.format(partial_injections))
        if (partial_injections and any(partial_injections[0].size() != p.size() for p in partial_injections)):
            raise ValueError('all partial injections must have the same length')
#            
        self._partial_injections = partial_injections
    
    def __repr__(self):
        r"""
        Describes a FinitelyGeneratedSubgroup by giving the rank of the ambient free
        group and the size of the Stallings graph (ie the length of the partial injections).
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [[0,3,None,4,None,2],[None,2,3,None,1,0]]
            sage: M = [PartialInjection(x) for x in L]
            sage: H = FinitelyGeneratedSubgroup(M)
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
        
        size must be at least 1 (checked by the method) and ambient_rank must be at least 0.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: H = FinitelyGeneratedSubgroup.random_instance(12)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 12 vertices
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup.random_instance(2, ambient_rank = 0)
            sage: H
            A subgroup of the free group of rank 0, whose Stallings graph has 1 vertices
            
        """
        if size < 1:
            raise ValueError('the first (size) argument must be at least 1')
        counter = 0
        while True:
            partial_injections = [PartialInjection.random_instance(size) for _ in range(ambient_rank)]
            H = FinitelyGeneratedSubgroup(partial_injections)
            counter +=1 
            if H.is_valid():
                if verbose:
                    print '{} tuple(s) of PartialInjections was(were) drawn'.format(counter)
                return H
            

    @staticmethod
    def from_digraph(G):
        r"""
        Assumes that G is a DiGraph with edge labels in [1..r], whose vertices are a
        set of non-negative integers including 0. In particular, the empty graph with
        no vertices is not admissible (not verified by the method).
        
        Returns the FinitelyGeneratedSubgroup whose Stallings graph is what
        results from folding G, using vertex 0 as the root.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: from stallings_graphs.about_words import random_word, bouquet
            sage: L = [random_word(100,2) for _ in range(10)]
            sage: G = bouquet(L)
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H    # random
            A subgroup of the free group of rank 2, whose Stallings graph has 450 vertices
            
            ::
            
            sage: V = [0]
            sage: E = []
            sage: G = DiGraph([V,E], format='vertices_and_edges', loops=True, multiedges=True)
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H
            A subgroup of the free group of rank 0, whose Stallings graph has 1 vertices
            
            ::
            
            sage: V = [0]
            sage: E = [(0,0,1)]
            sage: G = DiGraph([V,E], format='vertices_and_edges', loops=True, multiedges=True)
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H
            A subgroup of the free group of rank 1, whose Stallings graph has 1 vertices
        
        """
        GG = NT_fold(G)
        GGG = pruning(GG)
        partial_injections = DiGraph_to_list_of_PartialInjection(GGG)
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
            sage: H = FinitelyGeneratedSubgroup.from_generators(gens, alphabet_type='abc')
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 3 vertices
            
            ::
            
            sage: gens = [[1,2,5,-1,-2,2,1],[-1,-2,2,3],[1,2,3]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(gens)
            sage: H
            A subgroup of the free group of rank 5, whose Stallings graph has 3 vertices
            
            ::
            
            sage: L = []
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H
            A subgroup of the free group of rank 0, whose Stallings graph has 1 vertices
            
            ::
            
            sage: L = [[2]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 1 vertices
            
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


    def ambient_group_rank(self):
        r"""
        returns the rank of the ambient free group, that is, the number of partial
        injections defining self.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H.ambient_group_rank()
            2
            
            ::
            
            sage: L = []
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.ambient_group_rank()
            0

        """
        return len(self._partial_injections)
    
    def stallings_graph_size(self):
        r"""
        returns the size (number of vertices) of the Stallings graph
        of the subgroup -- that is, the length of each of the partial
        injections defining self.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H.stallings_graph_size()
            6
            
            ::
            
            sage: L = []
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.stallings_graph_size()
            1

        """
        if self._partial_injections:
            return self._partial_injections[0].size()
        else:
            return 1
    
    def rank(self):
        r"""
        returns the rank of the FinitelyGeneratedSubgroup, which is
        equal to 'edges' - 'vertices' + 1. 'vertices' is stallings_graph_size
        and 'edges' is the sum of the domain sizes of the partial injections.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H.rank()
            3
            
            sage: L = []
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.rank()
            0
        
        """
        number_of_edges = sum([p.domain_size() for p in self._partial_injections])
        rank = number_of_edges - self.stallings_graph_size() + 1
        return rank
    
    def stallings_graph(self):
        r"""
        returns the Stallings (di)graph of the subgroup (the base vertex is 0 by convention).
        The edge labels are of the form [1,...,r]
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: G = H.stallings_graph()
            sage: G
            Looped multi-digraph on 6 vertices
            
            ::
            
            sage: L = []
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: G = H.stallings_graph()
            sage: G
            Looped multi-digraph on 1 vertex

        """
        edges = []
        vertices = [0]
        if self._partial_injections:
            vertices = range(self.stallings_graph_size())
            partial_injections_as_lists = [pinj._list_of_images for pinj in self._partial_injections]
            for i,p in enumerate(partial_injections_as_lists):
                edges.extend([(j,image_j,i + 1) for (j,image_j) in enumerate(p)
                                            if not image_j is None])
        G = DiGraph([vertices, edges], format='vertices_and_edges', loops=True, multiedges=True)
        return G
    

    def show_Stallings_graph(self,alphabet_type='abc',visu_tool='tikz'):
        r"""
        Shows the Stallings graph of G, with base vertex 0.
        The variable alphabet_type decides whether the edge labels appear
        as a_1,...,a_r (alphabet_type='123') or as a,b,c,...,z (alphabet_type='abc').
        The variable visu_tools takes value 'plot' or 'tikz'. It determines
        the visualization tool: either graph.plot (with a color coding
        for the base vertex) or Sébastien Labbé's TikzPicture method. 

        
        EXAMPLE ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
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


    def is_valid(self, verbose=False):
        r"""
        returns True or False depending on whether the input indeed defines a
        subgroup:
        partial_injections must consist of PartialInjection s, the graph they define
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
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H.is_valid()
            True
            
            ::
            
            sage: M = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,2,1,None,4,3])]
            sage: K = FinitelyGeneratedSubgroup(M)
            sage: K.is_valid()
            False

        """
        
        from partial_injections import is_valid_partial_injection
        b1 = all(is_valid_partial_injection(p._list_of_images) for p in self._partial_injections)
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
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L1 = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H1 = FinitelyGeneratedSubgroup(L1)
            sage: L2 = [PartialInjection([1,2,None,5,3,4]), PartialInjection([0,3,5,None,None,None])]
            sage: H2 = FinitelyGeneratedSubgroup(L2)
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
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L1 = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H1 = FinitelyGeneratedSubgroup(L1)
            sage: L2 = [PartialInjection([1,2,None,5,3,4]), PartialInjection([0,3,5,None,None,None])]
            sage: H2 = FinitelyGeneratedSubgroup(L2)
            sage: H1.is_the_same_as(H2)
            True
            
        """

        result = True
        # first eliminate basic reasons for not being identical subgroups
        b = isinstance(self, FinitelyGeneratedSubgroup) and isinstance(other, FinitelyGeneratedSubgroup)
        bb = (self.ambient_group_rank() == other.ambient_group_rank())
        bbb = (self.stallings_graph_size() == other.stallings_graph_size())
        if not b:
            if verbose:
                print 'one of the arguments is not a FinitelyGeneratedSubgroup'        
            return False
        bb = (self.ambient_group_rank() == other.ambient_group_rank())
        if not bb:
            if verbose:
                print 'the ambient free groups of the arguments are different.'
            return False
        bbb = (self.stallings_graph_size() == other.stallings_graph_size())
        if not bbb:
            if verbose:
                print 'the Stallings graphs of the subgroups have different sizes.'
            return False
        #
        # another common reason for not being identical subgroups: the partial
        # injections cannot be translated to one another because they have different
        # orbit profiles (lists of lengths of sequences and of cycles)       
#        if b and bb and bbb:
        ambient_rank = self.ambient_group_rank()
        size = self.stallings_graph_size()
        s_list1 = [None for _ in range(ambient_rank)]
        c_list1 = [None for _ in range(ambient_rank)]
        s_list2 = [None for _ in range(ambient_rank)]
        c_list2 = [None for _ in range(ambient_rank)]
        for i in range(ambient_rank):
            s_list1[i],c_list1[i] = self._partial_injections[i].orbit_decomposition()
            s_list2[i],c_list2[i] = other._partial_injections[i].orbit_decomposition()

        c_lengths1 = [sorted([len(s) for s in c_list1[i]]) for i in range(ambient_rank)]
        s_lengths1 = [sorted([len(s) for s in s_list1[i]]) for i in range(ambient_rank)]
        c_lengths2 = [sorted([len(s) for s in c_list2[i]]) for i in range(ambient_rank)]
        s_lengths2 = [sorted([len(s) for s in s_list2[i]]) for i in range(ambient_rank)]

        b = (c_lengths1 == c_lengths2) and (s_lengths1 == s_lengths2)
        if not b:
            if verbose:
                print 'the orbit profiles of the partial injections are different.'
            return False

        # now try to build a permutation sigma, fixing 0 (the base vertex),
        # which maps (conjugates) each partial injection of self to the
        # corresponding partial injection of other
        
        # first locate every point in the orbit decompositions of the
        # partial injections of self and other.
#        if b:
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
#        if b:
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
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L1 = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H1 = FinitelyGeneratedSubgroup(L1)
            sage: L2 = [PartialInjection([1,2,None,5,3,4]), PartialInjection([0,3,5,None,None,None])]
            sage: H2 = FinitelyGeneratedSubgroup(L2)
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
        

    def basis(self, alphabet_type = '123'):
        r"""
        H is assumed to be a FinitelyGeneratedSubgroup. The output is
        a list of Words which form a basis of H.
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.basis()
            [word: -3,1,2,-1,-3, word: -1,3,3,-2,-1, word: -2,-1,2,1,-2,-1]
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup.random_instance(6)
            sage: H.basis() # random
            
        """
        G = self.stallings_graph()
        T,L,D = spanning_tree_and_paths(G)
        basis = []
        edge_set = set(G.edges()).difference(set(T.edges()))
        for e in edge_set:
            w = D[e[0]] + Word([e[2]]) + group_inverse(D[e[1]])
            if alphabet_type == 'abc':
                w = translate_numeric_Word_to_alphabetic(w)
            basis.append(w)
        return basis
    
    def intersection(self, K):
        r"""
        H (self), K are assumed to be FinitelyGeneratedSubgroup, representing subgroups of,
        respectively the rank rH free group and the rank rK free group.
        We understand both to be subgroups of the rank r free group, where r = max(rH,rK).
        
        Outputs the FinitelyGeneratedSubgroup representing the intersection of H and K, in the
        rank r free group.
        
        EXAMPLES ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[2,1,-2,2,1,-2], [2,3,1,-3,3,1,-2]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: M = ['ab','ba', 'bdaB']
            sage: K = FinitelyGeneratedSubgroup.from_generators(M, alphabet_type = 'abc')
            sage: H.intersection(K)
            A subgroup of the free group of rank 4, whose Stallings graph has 1 vertices
            
            ::
            
            sage: L = ['ab', 'aaBa', 'bbAb']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: M = ['ab', 'bbbb', 'baba', 'aa']
            sage: K = FinitelyGeneratedSubgroup.from_generators(M, alphabet_type = 'abc')
            sage: S = H.intersection(K)
            sage: S.basis()
            [word: 12, word: 2121, word: -1,2,-1,-1, word: 2,1,-2,1,-2,-2]
    
        """
        r = max(self.ambient_group_rank(),K.ambient_group_rank())
        GH = self.stallings_graph()
        GK = K.stallings_graph()
        GHK = fibered_product(GH,GK)
        V = GHK.connected_component_containing_vertex((0,0))
        G = GHK.subgraph(V)
        G = normalize_vertex_names(G)
        G = pruning(G)
        n = len(G.vertices())
        pinj = [PartialInjection([None for _ in range(n)]) for _ in range(r)]
        if G.edges():
            PI = DiGraph_to_list_of_PartialInjection(G)
            for a in range(len(PI)):
                pinj[a] = PI[a]
        return FinitelyGeneratedSubgroup(pinj)
    
    def is_malnormal(self):
        r"""
        H is assumed to be a FinitelyGeneratedSubgroup, representing a subgroup of
        the rank rH free group F.
    
        Outputs a Boolean stating whether H is malnormal in F.
    
        FUTURE WORK
        
        Think of adding a certificate (or witness) option: if the subgroup is not malnormal,
        give a Word u which labels a loop at two vertices, or such that the intersection of H
        and H^u is non-trivial.
        
        EXAMPLES ::
    
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[2,1,-2,2,1,-2], [2,3,1,-3,3,1,-2]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.is_malnormal()
            False
            
        ::
            
            sage: L = ['ab', 'aaBa', 'bbAb']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: H.is_malnormal()
            False
            
        ::
            sage: L = ['baB', 'ababa', 'aababbb']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: H.is_malnormal()
            True
            
        ::
            
            sage: M = ['ab', 'bbbb', 'baba', 'aa']
            sage: K = FinitelyGeneratedSubgroup.from_generators(M, alphabet_type = 'abc')
            sage: K.is_malnormal()
            False
            
        ::
            
            sage: H = FinitelyGeneratedSubgroup.from_generators(['a'], alphabet_type = 'abc')
            sage: H.is_malnormal()
            True
            
        ::
            
            sage: H = FinitelyGeneratedSubgroup([])
            sage: H.is_malnormal()
            True
    
        """
        G = self.stallings_graph()
        GG = fibered_product(G,G)
        CC = GG.connected_components()
        # Let baseCC be the connected component containing vertex (0,0) (isomorphic to G).
        # The E number of edges of GG outside baseCC is len(GG.edges()) - len(G.edges())
        # and the corresponding number of vertices V is len(GG.vertices()) - len(G.vertices()).
        # The connected components of GG other than baseCC are all trees if and only if
        # V - E = number of (non-base) connected components.
        # All together, the formula to verify is
        # len(GG.vertices()) + len(G.edges()) - len(G.vertices()) - len(GG.edges()) =
        # len(CC) - 1
        if len(GG.vertices()) + len(G.edges()) - len(G.vertices()) - len(GG.edges()) == len(CC) - 1:
            return True
        else:
            return False

    
    def image_of_word(self,w,qinitial=0,trace=False):
        r"""
        Assumes that self (H) is a FinitelyGeneratedSubgroup, w is a Word on a numerical alphabet and
        qinitial is a vertex of the Stallings graph GH of H.

        Computes the vertex reached by reading w from qinitial in GH.

        Returns the name of that vertex, or None if w cannot be read from qinitial.

        If trace=True, returns also the length of the longest prefix of w that can be read in GH
        starting at qinitial (that is len(w) if w can be read) and the last vertex visited.
        
        EXAMPLES ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = ['ab','ba', 'aBaa']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: w = Word([1,-2,1,-1,1])
            sage: H.image_of_word(w, qinitial = 0,trace = True)
            (2, 5, 2)
            
        ::

            sage: H.image_of_word(w)
            2
            
        ::
        
            sage: ww = Word([1,2,-1,-2])
            sage: H.image_of_word(ww)
            0

        ::

            sage: w = Word([2,2,-1])
            sage: H.image_of_word(w, qinitial = 0,trace = True)
            (None, 1, 2)

        ::

            sage: H.image_of_word(w) is None
            True

        ::

            sage: w = Word()
            sage: H.image_of_word(w, qinitial = 0,trace = True)
            (0, 0, 0)

        ::

            sage: H = FinitelyGeneratedSubgroup([])
            sage: w = Word([2,2,-1])
            sage: H.image_of_word(w, qinitial = 0,trace = True)
            (None, 0, 0)

        ::

            sage: w = Word()
            sage: H.image_of_word(w, qinitial = 0,trace = True)
            (0, 0, 0)

        """
        PI = self._partial_injections
        if not PI:
            if len(w) == 0:
                return (qinitial, 0, qinitial) if trace else qinitial
            else:
                return (None, 0, qinitial) if trace else None
        # now if PI is not the empty list
        PIinv = [p.inverse_partial_injection() for p in PI]
        PI = [p._list_of_images for p in PI]
        PIinv = [p._list_of_images for p in PIinv]
        q = qinitial
        length_read = 0
        last_vertex_visited = qinitial
        r = self.ambient_group_rank()
        for a in w:
            if q is None:
                break
            if abs(a) > r:
                q = None
            else:
                if a > 0:
                    nextq = PI[a - 1][q]
                elif a < 0:
                    nextq = PIinv[-a - 1][q]
                else:
                    raise ValueError('the word w contains 0, an illegal character')
                if not nextq is None:
                    last_vertex_visited = nextq
                    length_read += 1
                q = nextq
        return (q, length_read, last_vertex_visited) if trace else q
    

    def contains_element(self, w, alphabet_type = '123'):
        r"""
        Assumes that self (H) is a FinitelyGeneratedSubgroup, w is a Word on a numerical alphabet
        (alphabet_type = '123') or on a letter alphabet (alphabet_type = 'abc').

        Outputs a boolean according to whether H contains w.

        EXAMPLES ::

            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = ['ab','ba', 'aBaa']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: w = Word([1,-2,-2])
            sage: H.contains_element(w)
            False

        ::

            sage: w = Word('abba')
            sage: H.contains_element(w, alphabet_type = 'abc')
            True

        ::

            sage: w = Word()
            sage: H.contains_element(w)
            True

        ::

            sage: H = FinitelyGeneratedSubgroup([])
            sage: w = Word()
            sage: H.contains_element(w)
            True

        ::

            sage: w = Word([1,2,1])
            sage: H.contains_element(w)
            False

        """
        if alphabet_type == 'abc' and len(w) > 0:
            w = translate_alphabetic_Word_to_numeric(w)
        return (self.image_of_word(w) == 0)


    def contains_subgroup(self, other):
        r"""
        Assumes that self (H) and other (K) are FinitelyGeneratedSubgroup.

        Outputs a boolean according to whether H contains K.

        EXAMPLES ::

            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = ['ab','ba', 'aBaa']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: M = ['ab','ba']
            sage: K = FinitelyGeneratedSubgroup.from_generators(M, alphabet_type = 'abc')
            sage: H.contains_subgroup(K)
            True

        ::

            sage: w = Word('abba')
            sage: K = FinitelyGeneratedSubgroup.from_generators(['abb'], alphabet_type = 'abc')
            sage: H.contains_subgroup(K)
            False

        ::

            sage: H = FinitelyGeneratedSubgroup([])
            sage: H.contains_subgroup(K)
            False
            
            ::

            sage: K.contains_subgroup(H)
            True

        """
        B = other.basis()
        return all(self.contains_element(b) for b in B)

    def conjugated_by(self, w, alphabet_type = '123'):
        r"""
        Assumes that self (H) is a FinitelyGeneratedSubgroup, w is a Word (on a numerical or
        ordinary alphabet).

        Outputs the FinitelyGeneratedSubgroup representing w^{-1}Hw.
        
        EXAMPLES ::

            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = ['ab','ba', 'aBaa']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 4 vertices
            
        ::
        
            sage: w = Word('abBA')
            sage: K = H.conjugated_by(w, alphabet_type='abc')
            sage: H == K
            True
        
            sage: w1 = Word('bA')
            sage: K1 = H.conjugated_by(w1, alphabet_type='abc')
            sage: K1
            A subgroup of the free group of rank 2, whose Stallings graph has 4 vertices
            
        ::
        
            sage: w2 = Word('bAA')
            sage: K2 = H.conjugated_by(w2, alphabet_type='abc')
            sage: K2
            A subgroup of the free group of rank 2, whose Stallings graph has 5 vertices


        """
        n = self.stallings_graph_size()
        lenw = len(w)
        if alphabet_type == 'abc':
            w = translate_alphabetic_Word_to_numeric(w)
        G = self.stallings_graph()
        (q,m,qq) = self.image_of_word(w, qinitial = 0, trace = True)
        if q is None:
            G.add_vertices(range(n, n + lenw - m))
            if w[m] > 0:
                G.add_edge((qq, n, w[m]))
            else:
                G.add_edge((n, qq, -w[m]))
            for i in range(m + 1, lenw):
                if w[i] > 0:
                    G.add_edge((n + i - m - 1, n + i - m, w[i]))
                else:
                    G.add_edge((n + i - m, n + i - m - 1, - w[i]))
            future_base_vertex = n + lenw - m - 1
        else:
            future_base_vertex = q
#
        G = exchange_labels(G,0,future_base_vertex)
        return FinitelyGeneratedSubgroup.from_digraph(G)


    def is_conjugated_to(self, other, conjugator=False):
        r"""
        Return whether self and other are conjugated.

        If `H` and `K` are subgroups, a word `w` is a conjugator if `w^{-1} H w = K`. 

        INPUT:

        - ``other``-- finitely generated subgroup of a free group.
        - ``conjugator``-- boolean (default: ``False``); if ``True``, then output is `(b, w)`,
          where `b` is a boolean and `w` is either a word or ``None``.

        OUTPUT: 

        - either a boolean or, if ``conjugator`` is ``True``, a tuple consisting
          of a boolean and a word or ``None``.

        EXAMPLES::

            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: generators = ['abCA', 'abbaBA', 'aCacA', 'abbbcA']
            sage: H = FinitelyGeneratedSubgroup.from_generators(generators, alphabet_type='abc')
            sage: other_gens = ['ba', 'bbcb', 'bbcc', 'bbaBB']
            sage: K = FinitelyGeneratedSubgroup.from_generators(other_gens, alphabet_type='abc')
            sage: H.is_conjugated_to(K)
            True
            
            ::
            
            sage: b,w = H.is_conjugated_to(K,conjugator=True)
            sage: w
            word: 13

        """
        GH = self.stallings_graph()
        if conjugator:
            CRGH,w1 = cyclic_reduction(GH,trace=True)
        else:
            CRGH = cyclic_reduction(GH)
        vCRGH = len(CRGH.vertices())
        #
        GK = other.stallings_graph()
        if conjugator:
            CRGK,w3 = cyclic_reduction(GK,trace=True)
        else:
            CRGK = cyclic_reduction(GK)
        vCRGK = len(CRGK.vertices())
        #
        if vCRGH != vCRGK:
            return (False, None) if conjugator else False
        #
        KK = FinitelyGeneratedSubgroup.from_digraph(CRGK)
        for v in CRGH.vertices():
            modifiedCRGH = exchange_labels(CRGH,0,v)
            HH = FinitelyGeneratedSubgroup.from_digraph(modifiedCRGH)
            if HH == KK:
                if conjugator:
                    T,list_of_leaves,path_in_tree = spanning_tree_and_paths(CRGH)
                    w2 = path_in_tree[v]
                    w = w1 + w2 + group_inverse(w3)
                    return (True,w)
                else:
                    return True
        return (False, None) if conjugator else False


    

                    


    
    

    

