# -*- coding: utf-8 -*-
r"""
The methods for the class ``FGSubgroup_of_modular`` use a number of ancillary functions.

We have the functions

- ``is_valid_for_modular``, to check whether a list of two objects of type ``PartialInjection`` determine a subgroup
of the modular group.

- ``is_valid_Word_for_modular``, to check whether an object of type ``Word`` is a valid representation of an element
of the modular group (not necessarily in normal form).

- ``is_in_modular_normal_form``, to check whether an object of type ``Word`` is in normal form for the modular group.

- ``modular_group_normalization``, to turn an object of type ``Word`` into its normal form.

- ``pruning_modular_version``, to prune a rooted ``DiGraph`` in the modular sense (make sure that every vertex but
the root is adjacent to an `a`- and a `b`-edge).

- ``plot_for_modular`` and ``tikz_for_modular``, to prepare the visualization of the Stallings graph of a subgroup
of the modular group in a graphically attractive way.

- ``visualization_graph_and_tree_modular_version``, to visualize the Stallings graph of a subgroup of the modular
group and a designated spanning tree in a graphically attractive way (for ``plot`` only).

- ``spanning_tree_and_paths_modular_version``, to compute a spanning tree, the list of its leaves and the geodesics
from the root, in a way that guarantees that the isolated `b`-edges and 2 edges from every `b`-triangle are included
in the tree.


AUTHOR:

- Pascal WEIL, CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr> (2020-11-19): initial version

"""

from sage.combinat.words.word import Word

from stallings_graphs import *
from stallings_graphs.about_words import is_valid_Word, rank, translate_alphabetic_Word_to_numeric, alphabetic_inverse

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
    
        sage: from stallings_graphs import *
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
        elif L0[h] == False:
            if verbose:
                print('vertex ',h,' is not adjacent to an `a`-labeled edge')
            check = False
        if L1[h] and L1[L1[h]] and L1[L1[L1[h]]] != h:
            if verbose:
                print('problem with the second partial injections on input', h)
            check = False
        elif L1[h] == None and all(L1[i] == h for i in range(n)):
            if verbose:
                print('vertex ',h,' is not adjacent to a `b`-labeled edge')
            check = False                      
    # must still check connectedness
    E = []
    for i in range(n):
        if L0[i]:
            E.append((i,L0[i]))
        if L1[i]:
            E.append((i,L1[i]))
    H = FinitelyGeneratedSubgroup(L)
    G = H.stallings_graph()
    check = G.is_connected()
    return check

##########################
### about words ##########
##########################

def is_valid_Word_for_modular(w):
    r"""
    Return whether ``w`` is a valid Word for the modular group: is of type ``Word`` and has letters
    `a`, `A`, `b`, `B`.
    
    INPUT:
    
        - ``w`` -- ``Word``
    
    OUTPUT:
    
        - boolean
        
    EXAMPLES::
    
        sage: from stallings_graphs.modular_misc import is_valid_Word_for_modular, is_valid_Word
        sage: w = Word([1,2,-2,1])
        sage: is_valid_Word_for_modular(w)
        False
        
        ::
        
        sage: w = Word('baBbA')
        sage: is_valid_Word_for_modular(w)
        True
        
        ::
        
        sage: w = Word()
        sage: is_valid_Word_for_modular(w)
        True
        
    """
    if is_valid_Word(w, alphabet_type='abc') and rank(translate_alphabetic_Word_to_numeric(w)) <= 2:
        return True
    return False
    

def is_in_modular_normal_form(w):
    r"""
    Return whether this word is in modular normal form. A normal form is an alternation of
    `a` and `b` or `B` (no `A`).
    
    `w` is expected to be a ``Word`` on the 2-letter alphabetical alphabet.
    
    INPUT:

        - ``w`` -- ``Word``
        - ``check`` -- boolean

    OUTPUT:

        - boolean
                
    EXAMPLES ::
    
        sage: from stallings_graphs.modular_misc import is_in_modular_normal_form
        sage: from stallings_graphs.about_words import is_valid_Word
        sage: w = Word('abaBabaB')
        sage: is_in_modular_normal_form(w)
        True
        
    ::
        
        sage: u = Word('abABabaB')
        sage: is_in_modular_normal_form(u)
        False
        
    ::
        
        sage: u = Word('abaBBabaB')
        sage: is_in_modular_normal_form(u)
        False
        
    ::
        
        sage: u = Word('A')
        sage: is_in_modular_normal_form(u)
        False
        
    ::
        
        sage: u = Word('a')
        sage: is_in_modular_normal_form(u)
        True

    ::
        
        sage: u = Word()
        sage: is_in_modular_normal_form(u)
        True
        
    """
    if not is_valid_Word_for_modular(w):
        raise ValueError('the argument is not a valid (alphabetic) Word for the modular group')
    if len(w) == 0:
        return True
    if w[-1] == 'A':
        return False
    if len(w) > 0:
        return not any(w[i] == 'A' or w[i] == w[i+1] or alphabetic_inverse(w[i]) == w[i+1] for i in range(len(w)-1))


def modular_group_normalization(w,check=False):
    r"""
    Return the reduced word that is equivalent to this word.
    
    `w` is expected to be a ``Word`` on alphabet `a, b, A, B`. The option ``check = True``
    verifies that this is the case. The normal form equivalent to a word `w` is obtained
    from `w` by repeatedly deleting pairs of consecutive letters which are mutually
    inverse, replacing `A` by `a`, deleting pairs of consecutive `a`, replacing pairs of
    consecutive `b` by `B` and pairs of consecutive `B` by `b`.
    
    INPUT:

        - ``w`` -- ``Word``
        - ``check`` -- boolean

    OUTPUT:

        - ``Word``
                
    EXAMPLES ::
    
        sage: from stallings_graphs.modular_misc import modular_group_normalization
        sage: from stallings_graphs.about_words import is_valid_Word
        sage: w = Word('abbABaabbA')
        sage: modular_group_normalization(w)
        word: aBaba
    
    ALGORITHM:
    
    This method implements the classical algorithm, based on the usage of a pushdown
    automaton.
            
    """
    if check == True:
        if not(is_valid_Word_for_modular(w)):
            raise ValueError('the argument is not a valid Word for the modular group')
    if len(w) < 1:
        return w
    stack = []
    for i in range(len(w)):
        if w[i] == 'a' or w[i] == 'A':
            if stack == [] or stack[-1] != 'a':
                stack.append('a')
            else:
                stack = stack[:-1]
        if w[i] == 'b':
            if stack == [] or stack[-1] == 'a' or stack[-1] == 'A':
                stack.append('b')
            elif stack[-1] == 'B':
                stack = stack[:-1]
            else:
                # now stack[-1] is 'b'
                stack = stack[:-1]
                stack.append('B')
        if w[i] == 'B':
            if stack == [] or stack[-1] == 'a' or stack[-1] == 'A':
                stack.append('B')
            elif stack[-1] == 'b':
                stack = stack[:-1]
            else:
                # now stack[-1] is 'B'
                stack = stack[:-1]
                stack.append('b')
    return Word(stack)

##########################
### about automata #######
##########################

def pruning_modular_version(G,root=0):
    r"""
    Prune a graph in the modular sense. That is, remove the vertices other than the root, that are not adjacent
    to both a 1- and a 2-labeled edge.
    
    ``G`` is expected to be a graph with edges labeled 1 or 2, already folded in the usual (free group) sense and
    such that the 1-labeled edges define an involution on its domain.
    
    INPUT:
    
    - ``G`` -- ``DiGraph``
    - ``root`` -- a vertex of ``G``
    
    OUPTUT:
    
    - ``DiGraph``
    
    EXAMPLES::
    
        sage: from stallings_graphs.modular_misc import pruning_modular_version
        sage: V = range(9)
        sage: E1 = [(1,2,1), (2,1,1), (4,4,1), (0,5,1), (5,0,1), (6,6,1), (7,8,1), (8,7,1)]
        sage: E2 = [(0,1,2), (2,4,2), (4,3,2), (3,2,2), (5,6,2), (6,7,2), (7,5,2)]
        sage: G = DiGraph([V,E1+E2], format='vertices_and_edges', loops=True, multiedges=True)
        sage: G
        Looped multi-digraph on 9 vertices
        
        ::
        
        sage: PG = pruning_modular_version(G,root=0)
        sage: PG
        Looped multi-digraph on 6 vertices
        
    
    """
    done = False
    while not done:
        dropV = []
        for v in G.vertices():
            if v != root:
                keepa = False
                keepb = False
                for w in G.vertices():
                    if (v,w,1) in G.edges():
                        keepa = True
                    if (v,w,2) in G.edges() or (w,v,2) in G.edges():
                        keepb = True
                keep = keepa and keepb
                if not keep:
                    dropV.append(v)
        if len(dropV) == 0:
            done = True
        G.delete_vertices(dropV)
    from stallings_graphs.about_automata import normalize_vertex_names
    G = normalize_vertex_names(G)
    return G

################################
### about visualization ########
################################

def plot_for_modular(G):
    r"""
    Return a graphics object, representing the graph ``G`` with undirected red edges (those labeled `a`)
    and directed blue edges (those labeled `b`). This is to be used with argument ``visu_tool='plot'`` in the
    visualization of the Stallings graph of a ``FGSubgroup_of_modular``.
            
    INPUT:

        - ``G`` -- ``DiGraph``

    OUTPUT: 

        - graphics object

    EXAMPLES::
    
        sage: from stallings_graphs import PartialInjection, FGSubgroup_of_modular
        sage: from stallings_graphs.modular_misc import plot_for_modular
        sage: L = [[5, 4, 3, 2, 1, 0, 9, 8, 7, 6],[1, 2, 0, 3, 9, 6, 7, 5, 8, None]]
        sage: M = [PartialInjection(x) for x in L]
        sage: H = FGSubgroup_of_modular(M)
        sage: G = H.stallings_graph()
        sage: print(plot_for_modular(G))
        Graphics object consisting of 45 graphics primitives            
    """
    P0 = G.plot(save_pos = True, axes=False, spring=True)
    positions = G.get_pos()
    Ea = []
    Eb = []
    for e in G.edges():
        if e[2] == 1:
            Ea.append((e[0],e[1]))
        if e[2] == 2:
            Eb.append((e[0],e[1]))
    Ga = Graph([G.vertices(),Ea], format='vertices_and_edges', loops=True, multiedges=False)
    Gb = DiGraph([G.vertices(),Eb], format='vertices_and_edges', loops=True, multiedges=False)
#
    V = G.vertices()
    V.remove(0)
    Pb = Gb.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False, edge_color = 'blue', spring=True)
    Pa = Ga.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False, edge_color = 'red', spring=True)
    return Pa+Pb


def tikz_for_modular(latex_representation):
    r"""
    Modifies a ``TikzPicture`` object (from Sébastien Labbé's package) representing a subgroup of the modular group
    into a new ``TikzPicture`` object with undirected red edges (those labeled `a`) and directed blue edges (those
    labeled `b`).
    
    ``latex_representation`` is expected to be a ``TikzPicture`` object representing a graph with edge labels `a`
    and `b` and vertex set `[0..n]`.
        
    INPUT:

        - ``latex_representation`` -- ```TikzPicture`` object

    OUTPUT: 

        - ``TikzPicture`` object

    EXAMPLES::
    
        sage: from stallings_graphs import PartialInjection, FGSubgroup_of_modular
        sage: from stallings_graphs.modular_misc import tikz_for_modular
        sage: L = [[5, 4, 3, 2, 1, 0, 9, 8, 7, 6],[1, 2, 0, 3, 9, 6, 7, 5, 8, None]]
        sage: M = [PartialInjection(x) for x in L]
        sage: H = FGSubgroup_of_modular(M)
        sage: HF = H.canonical_in_free()
        sage: latex_representation = HF.show_Stallings_graph(alphabet_type = 'abc', visu_tool='tikz')
        sage: tikz_for_modular(latex_representation)
        \documentclass[tikz]{standalone}
        \standaloneconfig{border=4mm}
        \usepackage{amsmath}
        \begin{document}
        <BLANKLINE>
        \begin{tikzpicture}[>=latex,line join=bevel,]
        %%
        \node (node_0) at (85.0bp,426.5bp) [draw,color=green!60!black,draw=none] {$0$};
          \node (node_1) at (151.0bp,357.0bp) [draw,draw=none] {$1$};
        ...
        ... 45 lines not printed (3812 characters in total) ...
        ...
        %
          \draw [red,-] (node_9) ..controls (174.5bp,201.17bp) and (175.07bp,181.73bp)  .. (node_6);
        %
        %
        \end{tikzpicture}
        \end{document}

    """
    from slabbe import TikzPicture
    latex_string = latex_representation.content()
    latex_lines = latex_string.splitlines()
    latex_lines[2] = latex_lines[2].replace('draw,','draw,color=green!60!black,')
    for i in range(len(latex_lines)):
        if latex_lines[i].endswith('a$};') or latex_lines[i].endswith('b$};'):
            # line i specifies an a- or a b- edge label
            essayer_edge = True
            j = i-1
            while essayer_edge:
                if latex_lines[j].find('black') > 0:
                    essayer_edge = False
                else:
                    j = j-1
            # line j specifies the nodes between which that edge is drawn
            if latex_lines[i][-4] == 'b':
                latex_lines[j] = latex_lines[j].replace('black','blue')
    #            
            if latex_lines[i][-4] == 'a':
#                first_location = latex_lines[j].find('node_')
#                h = first_location+6
#                essayer = True
#                while essayer:
#                    if latex_lines[j][h]==')':
#                        essayer = False
#                    else: h = h+1
#                first_node = int(latex_lines[j][first_location+5:h])
#        #
#                h = -2
#                essayer = True
#                while essayer:
#                    if latex_lines[j][h]=='_':
#                        essayer = False
#                    else:
#                        h = h-1
#                second_node = int(latex_lines[j][h+1:-2])
#              
#                if second_node < first_node:
#                    latex_lines[j] = '%'
#                else:
#                    latex_lines[j] = latex_lines[j].replace('black','red')
#                    latex_lines[j] = latex_lines[j].replace('->','-')
                latex_lines[j] = latex_lines[j].replace('black','red')
                latex_lines[j] = latex_lines[j].replace('->','-')
            latex_lines[i] = '%'
    new_latex_representation = str('')
    for string in latex_lines:
        new_latex_representation = new_latex_representation + '\n' + string
    return TikzPicture(new_latex_representation, standalone_options=["border=4mm"])
    

def visualization_graph_and_tree_modular_version(G,T,visu_tool='plot'):
    r"""
    Return a graphic object, representing the graph ``G`` with undirected red edges (those labeled `a`)
    and directed blue edges (those labeled `b`). The edges of the tree ``T`` are represented with dotted lines.
    
    ``G`` is expected to be a ``DiGraph`` with edge labels 1 and 2 and vertex set `[0..n]`. ``T`` is expected
    to be a subgraph of ``G``. The argument ``visu_tool`` prepares the usage of the ``plot`` method for graphs
    (``visu_tool='plot'``) or of Sébastien Labbé's ``TikzPicture`` method (``visu_tool='tikz'``). 
        
    INPUT:

        - ``G`` -- ``DiGraph``
        
        - ``T`` -- ``DiGraph``

        - ``visu_tool`` -- string, which can be either ``'plot'`` or ``'tikz'``

    OUTPUT: 

        - graphics object

    EXAMPLES::
    
        sage: from stallings_graphs import FGSubgroup_of_modular
        sage: from stallings_graphs.modular_misc import visualization_graph_and_tree_modular_version
        sage: from stallings_graphs.modular_misc import spanning_tree_and_paths_modular_version
        sage: L = ['Babab','aBababa','babaBa']
        sage: H = FGSubgroup_of_modular.from_generators(L)
        sage: G = H.stallings_graph()
        sage: T,L,D = spanning_tree_and_paths_modular_version(G)
        sage: print(visualization_graph_and_tree_modular_version(G,T))
        Graphics object consisting of 67 graphics primitives
        
    ::
    
#        sage: GGG = visualization_graph_and_tree_modular_version(G,T,visu_tool='tikz')
#        sage: from slabbe import TikzPicture
#        sage: t = TikzPicture.from_graph(G, merge_multiedges=False, edge_labels=True, color_by_label=False, prog='dot')
#        sage: t.tex()         # not tested
#        sage: t.pdf()         # not tested
#        sage: t.png()         # not tested
#    
#    TESTS:
#
#    Dear User, we made sure that production of images works::
#    
#        sage: _ = t.tex()
#        sage: _ = t.pdf(view=False)
#        sage: _ = t.png(view=False)
    
    """
    P0 = G.plot(save_pos = True, axes=False)
    positions = G.get_pos()
    Ea = []
    Eb = []
    ETa = []
    ETb = []
    for e in G.edges():
        if e[2] == 1:
            if e in T.edges() or (e[1],e[0],1) in T.edges():
                ETa.append((e[0],e[1]))
            else:
                Ea.append((e[0],e[1]))
        if e[2] == 2:
            if e in T.edges():
                ETb.append((e[0],e[1]))
            else:
                Eb.append((e[0],e[1]))
    Ga = Graph([G.vertices(),Ea], format='vertices_and_edges', loops=True, multiedges=False)
    Gb = DiGraph([G.vertices(),Eb], format='vertices_and_edges', loops=True, multiedges=False)
    Ta = Graph([G.vertices(),ETa], format='vertices_and_edges', loops=True, multiedges=False)
    Tb = DiGraph([G.vertices(),ETb], format='vertices_and_edges', loops=True, multiedges=False)
#
    if visu_tool == 'plot':
        V = G.vertices()
        V.remove(0)
        PGb = Gb.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False,
             edge_color = 'blue')
        PGa = Ga.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False,
             edge_color = 'red', spring = True)
        PTb = Tb.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False,
             edge_color = 'blue', edge_style='dashed', spring = True)
        PTa = Ta.plot(pos = positions, axes=False, vertex_colors = {"green" : [0], "white" : V}, edge_labels=False,
             edge_color = 'red', edge_style='dashed', spring = True)
        return PGa+PGb+PTa+PTb
    elif visu_tool == 'tikz':
        from slabbe import TikzPicture
#        return TikzPicture.from_graph(GG, merge_multiedges=False, edge_labels=True, color_by_label=False, prog='dot')
        raise ValueError('not yet implemented')





##########################
### about bases ##########
##########################

def spanning_tree_and_paths_modular_version(G,root=0):
    r"""
    Return a spanning tree `T` of this ``DiGraph`` containing the given seed, a list of the leaves of `T`,
    and shortest paths in `T`, from the root to each vertex. The seed is a forest in `G`.
    
    ``G`` is expected to be a ``DiGraph`` with numerical edge labels 1 or 2. Computes a spanning tree `T`
    (also a ``DiGraph``) by `\textit{breadth first search}` starting at vertex ``root``, prioritizing the 2-labeled
    edges --, along with a list of the non-root leaves of `T`, and a dictionary associating with each vertex `v`
    the word labeling the geodesic path in `T` from ``root`` to `v`.
    
    INPUT:

    - ``G`` -- ``DiGraph``
    - ``root`` -- a vertex of ``G``

    OUTPUT: 

    - a triple consisting of a ``DiGraph``, a list and a dictionary

    EXAMPLES::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_bases import spanning_tree_and_paths
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: H = FinitelyGeneratedSubgroup.from_generators(L)
        sage: G = H.stallings_graph()
        sage: T,list_of_leaves,path_in_tree = spanning_tree_and_paths(G)
        sage: T
        Multi-digraph on 12 vertices
        
    ::
        
        sage: list_of_leaves
        [2, 10, 3, 6, 5]
        
    ::
        
        sage: path_in_tree
        {0: word: ,
         1: word: 3,
         2: word: 31,
         3: word: -3,1,
         4: word: -3,
         5: word: 1,2,-1,
         6: word: -2,-1,
         7: word: -2,
         8: word: 1,
         9: word: 12,
         10: word: -1,3,
         11: word: -1}
        
    """
    visited_vertices = set()
    visited_vertices.add(root)
    visited_edges = []
    to_be_handled = [root]
    visited_edges = []
    list_of_leaves = []
    path_in_tree = {}
    path_in_tree[root] = Word()
    #
    # new attempt in BFS, prioritizing b and B neighbors in global graph G
    while to_be_handled:
        v = to_be_handled[0]
        to_be_handled[:1] = []
        is_leaf = True
        if v == root:
            is_leaf = False
        # check whether visited already? no, because when a vertex is added to be handled, it is also added to visited.
        for w in G.neighbors_out(v):
            if w not in visited_vertices and (v,w,2) in G.edges():
                visited_vertices.add(w)
                visited_edges.append((v,w,2))
                to_be_handled.append(w)
                path_in_tree[w] = path_in_tree[v] + Word('b')
                is_leaf = False
        for w in G.neighbors_in(v):
            if w not in visited_vertices and (w,v,2) in G.edges():
                visited_vertices.add(w)
                visited_edges.append((w,v,2))
                to_be_handled.append(w)
                path_in_tree[w] = path_in_tree[v] + Word('B')
                is_leaf = False
        for w in G.neighbors_out(v):
            if w not in visited_vertices and (v,w,1) in G.edges():
                visited_vertices.add(w)
                visited_edges.append((v,w,1))
                to_be_handled.append(w)
                path_in_tree[w] = path_in_tree[v] + Word('a')
                is_leaf = False
        if is_leaf:
            list_of_leaves.append(v)
    return DiGraph(visited_edges,multiedges = True), list_of_leaves, path_in_tree         



