# -*- coding: utf-8 -*-
r"""
The class FinitelyGeneratedSubgroup to represent finitely generated subgroups of free groups

This file contains the definition of the class FinitelyGeneratedSubgroup and methods
for this class. The representation of a FinitelyGeneratedSubgroup is a tuple of partial
injections, which represent the Stallings graph of the subgroup.

Methods implemented in this file:
definition of a FinitelyGeneratedSubgroup from a list of generators (Words)
definition of a FinitelyGeneratedSubgroup from a DiGraph (by folding and pruning)
random instance
ambient_group_rank
stallings_graph_size
rank
stallings_graph
show_stallings_graph
is_valid -- checks the necessary properties of connectedness and trimness
eq
is_the_same_as -- used in eq
has_index -- returns the index, or None if the subgroup has infinite index
basis
intersection
is_malnormal -- whether the subgroup is malnormal and, optionally, computes a witness
contains_element -- whether the subgroup contains a given Word w
contains_subgroup -- whether the subgroup contains a given subgroup
conjugated_by -- computes the conjugate of a subgroup by a given word
is_conjugated_to -- whether two subgroups are conjugated and, optionally, computes a conjugating word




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

    sage: from stallings_graphs import FinitelyGeneratedSubgroup
    sage: from stallings_graphs.about_words import random_reduced_word
    sage: from stallings_graphs.about_automata import bouquet
    sage: L = [random_reduced_word(100,2) for _ in range(10)]
    sage: G = bouquet(L)
    sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
    sage: H    # random
    A subgroup of the free group of rank 2, whose Stallings graph has 965 vertices
    
    ::
    
    sage: H = FinitelyGeneratedSubgroup.random_instance(15)
    sage: H
    A subgroup of the free group of rank 2, whose Stallings graph has 15 vertices
    
AUTHORS:

- Pascal WEIL (2018-04-26): initial version
CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>


"""

from sage.structure.sage_object import SageObject
from sage.rings.integer_ring import ZZ
from sage.graphs.digraph import DiGraph
from sage.misc.cachefunc import cached_function
from sage.misc.latex import LatexExpr
#
from partial_injections import PartialInjection
from about_words import *
from about_automata import *
from about_folding import *
# remplacer * par le nom des fonctions utilisées


class FinitelyGeneratedSubgroup(SageObject):
    r"""
    Define the class FinitelyGeneratedSubgroup, which represents a subgroup of a free group.
    
    The representation of a finitely generated subgroup is by means of the partial
    injections (one per generator of the ambient free group) which define its Stallings
    graph. The Stallings graph of a subgroup is a uniquely defined finite directed graph,
    whose edges are labeled by positive letters, rooted in a designated
    vertex, subject to three conditions: connected, reduced (no two edges
    with the same label share the same initial (resp. terminal) vertex),
    and every vertex has valency 2 (in the underlying non-directed graph),
    except possibly for the root (aka base vertex). That is: a tuple of
    partial injections.

    A FinitelyGeneratedSubgroup can be created from:
    
    - a list of 'PartialInjection's. The 'PartialInjection's are expected to be
    of the same size.
    
    or

    - a list of words on a symmetrical alphabet: either a:z / A:Z (upper case
    is the inverse of lower case), so-called alphabet_type='abc' ; or 
    [-r..-1,1..r], so-called alphabet_type='123'.
    
    or
    
    - a labeled DiGraph with vertex set [0..n-1] and edge labels in a positive alphabet
    (a:z if alphabet_type='abc' or [1..r] if alphabet_type='123'). The DiGraph is 
    considered to be rooted at vertex 0.
    
    or
    
    - a random instance.
    
    """

    def __init__(self, partial_injections):
        r"""
        Create a FinitelyGeneratedSubgroup by specifying the list of objects of the
        class PartialInjection, which determines its Stallings graph.
        
        The 'PartialInjection's are expected to have the same size, and their graph of
        transitions must be connected, with every vertex except possibly 0 of valency at least 2.
        NB - The first property is verified in __init__, the other properties are not verified.
        
        INPUT:

        - ``partial_injections`` -- list of objects from the class PartialInjection.

        OUTPUT:

        - an object of class FinitelyGeneratedSubgroup.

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
            
        .. WARNING::

            An exception will be raised if the input is not a list or if the PartialInjection
            in that list do not have the same size. There will be trouble if the input is a list
            of other objects than PartialInjection s.
            A list of r PartialInjections of the form [None] yields the trivial subgroup
            in the rank r free group (including if r = 0).
            If the graph defined by the input list of PartialInjection is not connected or if a
            vertex other than the base vertex 0 has valency 1, the definition will go through
            but the object will not represent a subgroup of a free group.
            
        """

        if not isinstance(partial_injections, list):
            raise TypeError('partial_injections(={}) must be of type list'.format(partial_injections))
        if (partial_injections and any(partial_injections[0].size() != p.size() for p in partial_injections)):
            raise ValueError('all partial injections must have the same length')
#            
        self._partial_injections = partial_injections
    
    def __repr__(self):
        r"""
        Describe a FinitelyGeneratedSubgroup.
        
        The description consists in giving the rank of the ambient free group, that is,
        the length of the list of PartialInjection s which define the FinitelyGeneratedSubgroup;
        and the size of the Stallings graph, that is, the length of the partial injections.
        
        INPUT:

        - ``self`` -- an object of the class FinitelyGeneratedSubgroup.

        OUTPUT:

        - a sentence describing the corresponding subgroup of a free group.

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
        Return a randomly chosen FinitelyGeneratedSubgroup.
        
        ``size`` is expected to be at least 1 and ``ambient_rank`` is expected to be
        at least 0 (a ValueError will be raised otherwise).
        The FinitelyGeneratedSubgroup is picked uniformly at random among the
        FinitelyGeneratedSubgroup's of the same size, with the same ambient free group rank.
        
        If the option ``verbose`` is set to True, also prints the number of attempts in the
        rejection algorithm.
        
        INPUT:

        - ``size`` -- integer
        - ``ambient_rank`` -- integer, default value 2
        - ``verbose`` -- a boolean, default value False

        OUTPUT: if verbose = False

        - an object of the class FinitelyGeneratedSubgroup
        
        otherwise
        
        - a tuple of an object of the class FinitelyGeneratedSubgroup and an integer

        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: H = FinitelyGeneratedSubgroup.random_instance(12)
            sage: H
            A subgroup of the free group of rank 2, whose Stallings graph has 12 vertices
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup.random_instance(2, ambient_rank = 0)
            sage: H
            A subgroup of the free group of rank 0, whose Stallings graph has 1 vertices
            
            ::
            
            sage: H,c = FinitelyGeneratedSubgroup.random_instance(12,3,verbose=True)
            sage: H
            A subgroup of the free group of rank 3, whose Stallings graph has 12 vertices
            
            ::
            
            sage: c #random
            1
            
            
        ALGORITHM:
        
        This uses a rejection algorithm. It consists in drawing uniformly at random
        a tuple of ``size`` partial injections, each of size ``ambient_rank`` and testing
        whether they define a valid FinitelyGeneratedSubgroup. If they do not, the tuple
        is tossed and another is drawn.
        
        For a justification, see [BNW2008] F. Bassino, C. Nicaud, P. Weil. Random generation of
        finitely generated subgroups of a free group, International Journal of Algebra and
        Computation 18 (2008) 1-31.
        

        """
        if size < 1:
            raise ValueError('the first (size) argument must be at least 1')
        if ambient_rank < 0:
            raise ValueError('the second (ambient_rank) argument must be at least 0')
        counter = 0
        while True:
            partial_injections = [PartialInjection.random_instance(size) for _ in range(ambient_rank)]
            H = FinitelyGeneratedSubgroup(partial_injections)
            counter +=1 
            if H.is_valid():
                return (H,counter) if verbose == True else H
            

    @staticmethod
    def from_digraph(G):
        r"""
        Return the FinitelyGeneratedSubgroup specified by a digraph.
        
        G is expected to be a DiGraph with edge labels in [1..r], whose vertices are a
        set of non-negative integers including 0 (no verification is made). In particular,
        the empty graph with no vertices is not admissible.        
        The Stallings graph of the FinitelyGeneratedSubgroup produced is obtained by choosing
        0 as the base vertex, folding and pruning G.
        
        INPUT:

        - ``G`` -- DiGraph
        
        OUTPUT:

        - an object of the class FinitelyGeneratedSubgroup
        
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = ['abaBa', 'BaBaB', 'cacBac', 'AbAbb']
            sage: from stallings_graphs.about_automata import bouquet
            sage: G = bouquet(L, alphabet_type='abc')
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H
            A subgroup of the free group of rank 3, whose Stallings graph has 14 vertices
            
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

            ::
            
            sage: V = [0]
            sage: E = [(0,0,3)]
            sage: G = DiGraph([V,E], format='vertices_and_edges', loops=True, multiedges=True)
            sage: H = FinitelyGeneratedSubgroup.from_digraph(G)
            sage: H
            A subgroup of the free group of rank 3, whose Stallings graph has 1 vertices
            
        .. WARNING::

            No exception will be raised if the input is not of the expected type.
        
        """
        GG = NT_fold(G)
        GGG = pruning(GG)
        partial_injections = DiGraph_to_list_of_PartialInjection(GGG)
        return FinitelyGeneratedSubgroup(partial_injections)
    

    @staticmethod
    def from_generators(generators, alphabet_type = '123'):
        r"""
        Return the FinitelyGeneratedSubgroup specified by a set of generators.
        
        generators is expected to be a list of valid Words, either numerical (on alphabet
        [1..r] and inverse letters [-r..-1]) or alphabetical (a:z / A:Z).
        The FinitelyGeneratedSubgroup produced represents the subgroup generated by these words.
        It is computed by operating a free group reduction on the elements of generators,
        and then creating the FinitelyGeneratedSubgroup specified by the bouquet graph defined
        by these words.
        
        INPUT:

        - ``generators`` -- a tuple of Words
        
        OUTPUT:

        - an object of the class FinitelyGeneratedSubgroup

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

        .. WARNING::

            No exception will be raised if the input is not of the expected type.
            ``generators`` can be an empty list.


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
        Return the rank of the ambient free group of this FinitelyGeneratedSubgroup.
        
        The rank of the ambient free group is the number of partial injections which
        specify this FinitelyGeneratedSubgroup.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:

        - an integer
        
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
        Return the size of this FinitelyGeneratedSubgroup.
        
        The size of the FinitelyGeneratedSubgroup is the number of vertices of the Stallings
        graph of the subgroup it represents. It is equal to the (common) length of the partial
        injections defining it.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:

        - an integer
        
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
        Return the rank of this FinitelyGeneratedSubgroup.
        
        The rank of this FinitelyGeneratedSubgroup is equal to 'edges' - 'vertices' + 1,
        where 'vertices' and 'edges' refer to the number of vertices and edges of the Stallings
        graph of the corresponding subgroup. In particular 'vertices' is stallings_graph_size
        and 'edges' is the sum of the domain sizes of the partial injections.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:

        - an integer
        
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
        Return the Stallings (di)graph of this FinitelyGeneratedSubgroup.
        
        Shows the Stallings graph of the subgroup of a free group represented
        by this FinitelyGeneratedSubgroup, an edge-labeled DiGraph. The vertex set
        is [0..n-1], where n is the size of the input. The base vertex is 0. If r is
        the ambient_group_rank of the input, each of the r partial injections defining the
        FinitelyGeneratedSubgroup specifies the edges labeled by that particular letter.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:

        - a DiGraph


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
    

    def show_Stallings_graph(self,alphabet_type='abc',visu_tool='plot'):
        r"""
        
        Show the Stallings graph of this FinitelyGeneratedSubgroup.
        
        Edge labels can be of the form a_1,...,a_r (alphabet_type='123') or of the form
        a,b,c,...,z (alphabet_type='abc'). The visualization tool can be graph.plot
        (with a color coding for the base vertex) or Sébastien Labbé's TikzPicture method,
        see http://www.slabbe.org/Sage. 

        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``alphabet_type`` -- a string which is either 'abc' or '123'
        - ``visu_tool`` -- a string which is either 'plot' or 'tikz'
        
        OUTPUT: if visu_tool is set to 'plot'

        - a visualization of the Stallings graph using graph.plot
        
        if visu_tool is set to 'tikz'
        
        - a visualization of the Stallings graph using TikzPicture. In this case, the output
        can be saved as a .png, .pdf or .tex file.
        

        EXAMPLE ::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H = FinitelyGeneratedSubgroup(L)
            sage: H.show_Stallings_graph(alphabet_type='abc',visu_tool='plot')
            Graphics object consisting of 28 graphics primitives
            
            ::
            
            sage: t = H.show_Stallings_graph(alphabet_type='abc',visu_tool='tikz')
            sage: # one can then type t.png, t.tex, t.pdf
        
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
        Return whether this FinitelyGeneratedSubgroup input really defines a subgroup.
        
        The input is expected to be an object of class FinitelyGeneratedSubgroup. If
        ``verbose`` is set to True, indications are given if the input is not valid, on
        the first reason encountered why it is the case. In order: not all elements of
        partial_injections are actually partial injections; the graph is not
        connected; some vertex other than 0 has degree less than 2.

        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``verbose`` -- a boolean
        
        OUTPUT:
        
        - a boolean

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
            
        ALGORITHM:
        
        The first verification is whether every element of the input's constitutive list of
        partial injections is indeed a valid partial injection. The fact that these partial
        injections all have the same size was checked when this list was made into a
        FinitelyGeneratedSubgroup. The next steps are to verify whether the graph
        induced by these partial injections is connected, and that all the vertices except
        for the base vertex (vertex #0) have degree at least 2.
        
        .. WARNING::
        
            It is not checked whether the input is of the correct type.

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
        Return whether these two FinitelyGeneratedSubgroup s represent the same subgroup.
        
        Both arguments are expected to be objects of class FinitelyGeneratedSubgroup. A ValueError
        is raised if other is not a FinitelyGeneratedSubgroup. The two objects
        represent the same subgroup if the Stallings graphs (or the tuple of PartialInjection s)
        coincide up to a relabeling of the vertices that fixes the base vertex (vertex 0).
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``other`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:
        
        - a boolean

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
            
            ::
            
            sage: H2 == H3
            False
            
            ::
            
            sage: H1 == H4
            True
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup.from_generators([])
            sage: K = FinitelyGeneratedSubgroup([])
            sage: H == K
            True
        
        ALGORITHM:
        
        The verification of equality is delegated to the is_the_same method.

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
        Return whether two FinitelyGeneratedSubgroup represent the same subgroup.
        
        The two first arguments are expected to be objects of class FinitelyGeneratedSubgroup.
        The two objects represent the same subgroup if the corresponding Stallings graphs (or
        the tuples of PartialInjection s) coincide up to a relabeling of the vertices that
        fixes the base vertex (vertex 0). That is: if the partial injections defining the second
        argument are obtained by conjugating the partial injections defining the first argument
        by a permutation which fixes 0.
        In verbose mode: details are given as to why the subgroups are not the same, or if they
        are, which permutation fixing 0 maps one Stallings graph to the other.
        In certificate mode: if the subgroups are the same, the output is (True,sigma)
        where sigma is a conjugating permutation; otherwise the output is (False,None)
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``other`` -- a FinitelyGeneratedSubgroup
        - ``certificate`` -- a boolean
        - ``verbose``-- a boolean
        
        OUTPUT: If ``certificate`` is set to False:
        
        - a boolean
        
        If ``certificate`` is set to True:
        
        - a tuple of the form (False,None) or (True,sigma) where sigma is the conjugating
        permutation

        EXAMPLES ::
            
            sage: from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
            sage: L1 = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,3,4,None,None,None])]
            sage: H1 = FinitelyGeneratedSubgroup(L1)
            sage: L2 = [PartialInjection([1,2,None,5,4,3]), PartialInjection([0,3,5,None,None,None])]
            sage: H2 = FinitelyGeneratedSubgroup(L2)
            sage: L3 = [PartialInjection([1,2,None,4,5,3]), PartialInjection([0,5,3,None,None,None])]
            sage: H3 = FinitelyGeneratedSubgroup(L3)
            sage: H1.is_the_same_as(H2)
            False
            
            ::
            
            sage: H1.is_the_same_as(H3)
            True
            
            ::
            
            sage: (b, tau) = H1.is_the_same_as(H3,certificate=True)
            sage: tau
            [0, 1, 2, 5, 3, 4]
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup([])
            sage: K = FinitelyGeneratedSubgroup.from_generators([])
            sage: b,tau = H.is_the_same_as(K,certificate=True)
            sage: (b,tau)
            (True, [0])
        
        ALGORITHM:
        
        One first checks whether both inputs have the same ambient free group rank and the
        same size. Then whether there is a permutation of the vertices other than the base
        vertex (vertex 0) which maps each partial injection of the first argument to the
        corresponding partial injection of the second. Since a ``True`` output is least
        likely, the algorithm eliminates the most common and superficial reason for
        not being the same: different profiles of partial injections (ordered lists of lengths
        of sequences, resp. cycles, in the two subgroups. Then the algorithm attempts to build
        a conjugating permutation (unique if it exists).        
        This results in a long code,  experimentally much faster to run (on randomly generated
        subgroups constructed to be conjugated) than the simpler algorithm relying on
        labeled graph isomorphism. 

        """
        b = isinstance(self, FinitelyGeneratedSubgroup) and isinstance(other, FinitelyGeneratedSubgroup)
        if not b:
            raise ValueError('both arguments must be instances of FinitelyGeneratedSubgroup')
        # first eliminate basic reasons for not being identical subgroups
        if self.ambient_group_rank() != other.ambient_group_rank():
            if verbose:
                print 'the ambient free groups of the arguments are different.'        
            return (False,None) if (certificate == True) else False
        if self.stallings_graph_size() != other.stallings_graph_size():
            if verbose:
                print 'the Stallings graphs of the subgroups have different sizes.'
            return (False,None) if (certificate == True) else False
        #
        # Now self and other are FinitelyGeneratedSubgroup, with the same ambient_group_rank
        # and the same stallings_graph_size. A common reason for not being identical subgroups
        # is that the partial injections cannot be translated to one another because they
        # have different orbit profiles (lists of lengths of sequences and of cycles).       
        ambient_rank = self.ambient_group_rank()
        size = self.stallings_graph_size()
        s_list1 = [None for _ in range(ambient_rank)]
        c_list1 = [None for _ in range(ambient_rank)]
        s_list2 = [None for _ in range(ambient_rank)]
        c_list2 = [None for _ in range(ambient_rank)]
        for i in range(ambient_rank):
            s_list1[i],c_list1[i] = self._partial_injections[i].orbit_decomposition()
            s_list2[i],c_list2[i] = other._partial_injections[i].orbit_decomposition()
        #
        c_lengths1 = [sorted([len(s) for s in c_list1[i]]) for i in range(ambient_rank)]
        s_lengths1 = [sorted([len(s) for s in s_list1[i]]) for i in range(ambient_rank)]
        c_lengths2 = [sorted([len(s) for s in c_list2[i]]) for i in range(ambient_rank)]
        s_lengths2 = [sorted([len(s) for s in s_list2[i]]) for i in range(ambient_rank)]
        #
        if (c_lengths1 != c_lengths2) or (s_lengths1 != s_lengths2):
            if verbose:
                print 'the orbit profiles of the partial injections are different.'
            return (False,None) if (certificate == True) else False
        #
        # now try to build a permutation sigma, fixing 0 (the base vertex),
        # which maps (conjugates) each partial injection of self to the
        # corresponding partial injection of other
        #
        # first locate every point in the orbit decompositions of the
        # partial injections of self and other.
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
        sigma = [0]
        sigma.extend([None for _ in range(1,size)])
        new_domain = set()
        new_domain.add(0)
        while new_domain:        
            x = new_domain.pop()
            for i in range(ambient_rank):
                if type1[i][x] == 'seq':
                    if type2[i][sigma[x]] == 'cyc':
                        if verbose:
                            print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                        return (False,None) if (certificate == True) else False
                    if len(s_list1[i][orbit1[i][x]]) != len(s_list2[i][orbit2[i][sigma[x]]]):
                        if verbose:
                            print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                        return (False,None) if (certificate == True) else False
                    if location1[i][x] != location2[i][sigma[x]]:
                        if verbose:
                            print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                        return (False,None) if (certificate == True) else False
                    # now these causes for failure are eliminated
                    for y in range(len(s_list1[i][orbit1[i][x]])):
                        if sigma[s_list1[i][orbit1[i][x]][y]] != None:
                            if sigma[s_list1[i][orbit1[i][x]][y]] != s_list2[i][orbit2[i][sigma[x]]][y]:
                                if verbose:
                                    print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                                return (False,None) if (certificate == True) else False
                        else:
                            sigma[s_list1[i][orbit1[i][x]][y]] = s_list2[i][orbit2[i][sigma[x]]][y]
                            new_domain.add(s_list1[i][orbit1[i][x]][y])
                #                    
                if type1[i][x] == 'cyc':
                    if type2[i][sigma[x]] == 'seq':
                        if verbose:
                            print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                        return (False,None) if (certificate == True) else False
                    if len(c_list1[i][orbit1[i][x]]) != len(c_list2[i][orbit2[i][sigma[x]]]):
                        if verbose:
                            print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                        return (False,None) if (certificate == True) else False
                    if location1[i][x] > location2[i][sigma[x]]:
                        cycle3 = [c_list2[i][orbit2[i][sigma[x]]][z] for z in range(location2[i][sigma[x]] - location1[i][x], len(c_list1[i][orbit1[i][x]]) + location2[i][sigma[x]] - location1[i][x])]
                    else:
                        cycle3 = [c_list2[i][orbit2[i][sigma[x]]][z] for z in range(location2[i][sigma[x]] - location1[i][x] - len(c_list1[i][orbit1[i][x]]), location2[i][sigma[x]] - location1[i][x])]
                    for y in range(len(c_list1[i][orbit1[i][x]])):
                        if sigma[c_list1[i][orbit1[i][x]][y]] != None:
                            if sigma[c_list1[i][orbit1[i][x]][y]] != cycle3[y]:
                                if verbose:
                                    print 'ambient group rank, Stallings graph size and orbit profiles are the same, but there is no conjugating permutation.'
                                return (False,None) if (certificate == True) else False
                        else:
                            sigma[c_list1[i][orbit1[i][x]][y]] = cycle3[y]
                            new_domain.add(c_list1[i][orbit1[i][x]][y])
#
        if verbose:
            print 'The permutation {} conjugates H1 to H2.'.format(sigma)
        return (True,sigma) if (certificate == True) else True
    
    def has_index(self):
        r"""
        Return the index of this subgroup if it is finite, ``None`` if the subgroup has infinite index.
        
        The input semigroup is expected to be an object of the class FinitelyGeneratedSubgroup.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT: an integer or ``None``
        
    
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.has_index()
            +Infinity
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup([])
            sage: H.has_index()
            1
            
            ::
            
            sage: HH = FinitelyGeneratedSubgroup.from_generators(['ab', 'ba', 'Abab'],alphabet_type = 'abc')
            sage: HH.has_index()
            2
            
            
        """
        if all(p.is_permutation() for p in self._partial_injections):
            return self.stallings_graph_size()
        else:
            from sage.rings.infinity import Infinity as oo
            return oo

    def basis(self, alphabet_type = '123'):
        r"""
        Return a basis of this subgroup.
        
        The input semigroup is expected to be an object of the class FinitelyGeneratedSubgroup.
        The variable ``alphabet_type`` determines whether the words in the output
        are numerical or alphabetic.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``alphabet_type`` -- a string, which is either 'abc' or '123'
        
        OUTPUT: A list of objects of the class Word
        
    
        EXAMPLES::
        
            sage: from stallings_graphs import FinitelyGeneratedSubgroup
            sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
            sage: H = FinitelyGeneratedSubgroup.from_generators(L)
            sage: H.basis()
            [word: -3,1,2,-1,-3, word: -1,3,3,-2,-1, word: -2,-1,2,1,-2,-1]
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup([])
            sage: H.basis()
            []
            
            ::
            
            sage: H = FinitelyGeneratedSubgroup.from_generators(['a'],alphabet_type = 'abc')
            sage: H.basis()
            [word: 1]
            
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
        Return the intersection of two subgroups.
        
        Both inputs are expected to be objects of class FinitelyGeneratedSubgroup. We
        understand both to be subgroups of the rank `r` free group, where `r` is the maximum
        of the ambient group ranks of the input subgroups. The intersection is also
        understood to be a subgroup of the same rank `r` free group.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``other`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT: 
        
        - A list of objects of the class Word
        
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

    def is_malnormal(self, alphabet_type='123', witness=False):
        r"""
        Return whether this subgroup is malnormal.
        
        The first argument is assumed to be an object of class FinitelyGeneratedSubgroup.
        The second argument determines whether words are to be represented numerically or
        alphabetically. This makes a difference only if ``witness`` is set to True. In that
        case, the output includes witness words `(s,t)` such that `s` belongs to the intersection
        of `H` and `t^{-1} H t`.

        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``alphabet_type`` -- a string which is either 'abc' or '123'
        - ``witness``-- a boolean
        
        OUTPUT: if ``witness``is set to False
        
        - a boolean
        
        if ``witness`` is set to True
        
        - a tuple of the form (True,None) if this subgroup is not malnormal, and
        of the form (False,(s,t)) if it is, where s and t are of the class Word.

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

        ::
            sage: L = ['aba', 'abb', 'aBababA']
            sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type='abc')
            sage: H.is_malnormal(alphabet_type='abc', witness=True)
            (False, (word: aba, word: aB))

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
            return True if witness == False else (True,None)
        # now the subgroup is not malnormal
        if witness == False:
            return False
        # now the subgroup is not malnormal and we need a witness
        baseCC = GG.connected_component_containing_vertex((0,0))
        CC.remove(baseCC)
        look_for_non_trivial_CC = True
        i = 0
        while look_for_non_trivial_CC:
            X = CC[i]
            GGX = GG.subgraph(vertices=X)
            if len(GGX.edges()) > len(X) - 1:
                look_for_non_trivial_CC = False
            else:
                i += 1
        # now X is an interesting connected component
        T,L,P = spanning_tree_and_paths(GGX,root=X[0])
        E = GGX.edges()
        F = T.edges()
        for e in F:
            E.remove(e)
        (p,q,a) = E[0]
        u = P[p] + Word([a]) + group_inverse(P[q])
        TG,LG,PG = spanning_tree_and_paths(G)
        s = free_group_reduction(PG[X[0][0]] + u + group_inverse(PG[X[0][0]]))
        t = free_group_reduction(PG[X[0][1]] + group_inverse(PG[X[0][0]]))
        return (False,(s,t)) if alphabet_type=='123' else (False,(translate_numeric_Word_to_alphabetic(s),translate_numeric_Word_to_alphabetic(t)))

    
    def contains_element(self, w, alphabet_type = '123'):
        r"""
        Return whether the subgroup contains the word w.
        
        `w` is expected to be a Word on a numerical alphabet (alphabet_type = '123') or
        on a letter alphabet (alphabet_type = 'abc').
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``w`` -- a Word
        - ``alphabet_type`` -- a string which is either 'abc' or '123'
        
        OUTPUT:
        
        - a boolean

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
        G = self.stallings_graph()
        return (image_of_word(G,w) == 0)


    def contains_subgroup(self, other):
        r"""
        Return whether the subgroup contains another subgroup.
        
        ``other`` is expected to be an object of class FinitelyGeneratedSubgroup.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``other`` -- a FinitelyGeneratedSubgroup
        
        OUTPUT:
        
        - a boolean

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
        Return the conjugate of this subgroup by the given word.
        
        ``w`` is expected to be a Word, on a numerical or letter alphabet, depending
        on the value of ``alphabet_type``. The conjugate of a subgroup `H` by a word `w`
        is the subgroup `w^{-1} H w`.
        
        INPUT:

        - ``self`` -- a FinitelyGeneratedSubgroup
        - ``w`` -- a Word
        - ``alphabet_type`` -- a string which can be either 'abc' or '123'
        
        OUTPUT:
        
        - a FinitelyGeneratedSubgroup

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
        (q,m,qq) = image_of_word(G, w, qinitial = 0, trace = True)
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

        If ``conjugator`` is set to True, the output will also include a conjugator (None if
        the two subgroups are not conjugated). A word `w` is a conjugator of `H` into `K` if
        `w^{-1} H w = K`. 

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


    

                    


    
    

    

