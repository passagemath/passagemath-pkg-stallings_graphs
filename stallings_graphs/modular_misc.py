# -*- coding: utf-8 -*-
r"""
The methods for the class ``FGSubgroup_of_modular`` use a number of ancillary functions. Here are functions which
relate to basic verifications, and to drawing the Stallings graphs of finitely generated subgroups of the modular group.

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
from sage.graphs.digraph import DiGraph
from sage.graphs.graph import Graph

from stallings_graphs import FinitelyGeneratedSubgroup, PartialInjection
# from stallings_graphs.about_words import is_valid_Word, rank, translate_alphabetic_Word_to_numeric, alphabetic_inverse

def is_valid_for_modular(L,verbose=False):
    r"""
    Check whether a list ``L`` determines a subgroup of the modular group: it must be a list of two objects of
    type ``PartialInjection``, of the same size, with ``L[0]`` an involution on its domain, and ``L[1]`` such that
    if `h` maps to `i` and `i` maps to `j`, then `j` maps to `h`; together, they must determine a connected graph;
    finally, every vertex, except maybe vertex 0, must be adjacent to an `a`- and a `b`-edge.
        
    INPUT:
    
    - L -- List
    
    OUTPUT:
    
    - boolean
    
    
    EXAMPLES ::
    
        sage: from stallings_graphs import *
        sage: from stallings_graphs.modular_misc import is_valid_for_modular
        sage: L0 = PartialInjection([3, 8, 9, 0, 4, 7, 6, 5, 1, 2, 11, 10])
        sage: L1 = PartialInjection([6, 3, 8, 11, None, 10, 9, 4, None, 0, None, 1])
        sage: is_valid_for_modular([L0,L1])
        True

    ::    
        sage: L0 = PartialInjection([7, 6, 2, 4, 3, 9, 1, 0, 10, 5, 8, None])
        sage: L1 = PartialInjection([1, 6, 5, 4, None, None, 0, 8, 9, 7, None, None])
        sage: is_valid_for_modular([L0,L1])
        False      
                
    """
    test = len(L) == 2 and isinstance(L[0], PartialInjection) and isinstance(L[1], PartialInjection)
    if not test:
        if verbose:
            print('the input must be a list of two PartialInjections')
        return False
    L0 = L[0]._list_of_images
    L1 = L[1]._list_of_images
    n = len(L0)
    if len(L1) != n:
        if verbose:
            print('both partial injections must have the same length')
        return False
    # now check that every vertex except the root is adjacent to an a-edge and a b-edge
    for h in range(1,n):
        if L0[h] == None and h not in L0:
            if verbose:
                print('vertex ', h, ' is not adjacent to an a-edge')
            return False
        if L0[h] != None and L0[L0[h]] != h:
            if verbose:
                print('the first partial injection is not an involution, see the orbit of ',h)
            return False
        #
        if L1[h] == None and h not in L1:
            if verbose:
                print('vertex ',h,' is not adjacent to a `b`-labeled edge')
            return False
        if L1[h] != None and L1[L1[h]] != None and L1[L1[L1[h]]] != h:
            if verbose:
                print('the second partial injection is not a possible "b"-transition, see the orbit of ', h)
            return False
    # now the set of a-edges and the set of b-edges are okay; check connectedness
    E = []
    for i in range(n):
        if L0[i] != None:
            E.append((i,L0[i]))
        if L1[i] != None:
            E.append((i,L1[i]))
    G = Graph(E,format='list_of_edges', loops=True, multiedges=True)
    if G.is_connected():
        return True
    else:
        if verbose:
            print('the induced graph is not connected')
        return False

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
    
        sage: from stallings_graphs.modular_misc import is_valid_Word_for_modular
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
    from stallings_graphs.about_words import is_valid_Word, rank, translate_alphabetic_Word_to_numeric
    if is_valid_Word(w, alphabet_type='abc') and rank(translate_alphabetic_Word_to_numeric(w)) <= 2:
        return True
    return False
    

def is_in_modular_normal_form(w):
    r"""
    Return whether this word is in modular normal form. A normal form is an alternation of
    `a` and (`b` or `B`). In particular, there should be no occurrence of `A`.
    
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
        from stallings_graphs.about_words import alphabetic_inverse
        return not any(w[i] == 'A' or w[i] == w[i+1] or alphabetic_inverse(w[i]) == w[i+1] for i in range(len(w)-1))


def modular_group_normalization(w,check=False):
    r"""
    Return the word in modular normal form that is equivalent to this word.
    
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
    return normalize_vertex_names(G)

################################
### about visualization ########
################################

def plot_for_modular(G):
    r"""
    Return a graphics object, representing the graph ``G`` with undirected red edges (those labeled `a`)
    and directed blue edges (those labeled `b`). This is meant to be used with argument
    ``visu_tool='plot'`` in the visualization of the Stallings graph of a ``FGSubgroup_of_modular``.
            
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
    for (u,v,i) in G.edges():
        if i == 1 and u > v:
            G.delete_edge((u,v,i))
    G.plot(save_pos = True)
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
    Modifies a ``TikzPicture`` object representing a subgroup of the modular group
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
        ...
        sage: tikz_for_modular(latex_representation)
        \documentclass[tikz]{standalone}
        \standaloneconfig{border=4mm}
        \begin{document}
        %
        \begin{tikzpicture}[>=latex,line join=bevel,]
        %%
        \node (node_0) at (85.0bp,426.5bp) [draw,color=green!60!black,draw=none] {$0$};
          \node (node_1) at (151.0bp,357.0bp) [draw,draw=none] {$1$};
        ---
        45 lines not printed (4526 characters in total).
        Use print to see the full content.
        ---
          \draw (287.0bp,9.0bp) node {$b$};
          \draw [black,->] (node_9) ..controls (174.47bp,201.75bp) and (175.08bp,181.56bp)  .. (node_6);
          \draw (183.5bp,183.0bp) node {$a$};
        %
        \end{tikzpicture}
        \end{document}
    """
    from sage.misc.latex_standalone import TikzPicture
    latex_string = latex_representation.content()
    latex_lines = latex_string.splitlines()
    latex_lines[2] = latex_lines[2].replace('draw,','draw,color=green!60!black,')
    for i in range(len(latex_lines)):
        if latex_lines[i].endswith('node {$1$};') or latex_lines[i].endswith('node {$2$};'):
            # line i specifies an 1- or a 2- edge label
            essayer_edge = True
            j = i-1
            while essayer_edge:
                if latex_lines[j].find('black') > 0:
                    essayer_edge = False
                else:
                    j = j-1
            # line j specifies the nodes between which that edge is drawn
            if latex_lines[i][-4] == '2':
                latex_lines[j] = latex_lines[j].replace('black','blue')
    #            
            if latex_lines[i][-4] == '1':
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
    new_latex_representation = str('%')
    for string in latex_lines:
        new_latex_representation = new_latex_representation + '\n' + string
    return TikzPicture(new_latex_representation, standalone_config=["border=4mm"])
    

def visualization_graph_and_tree_modular_version(G,T,visu_tool='plot'):
    r"""
    Return a graphic object, representing the graph ``G`` with undirected red edges (those labeled `a`)
    and directed blue edges (those labeled `b`). The edges of the tree ``T`` are represented with dotted lines.
    
    ``G`` is expected to be a ``DiGraph`` with edge labels 1 and 2 and vertex set `[0..n]`. ``T`` is expected
    to be a subgraph of ``G``. The argument ``visu_tool`` prepares the usage of the ``plot`` method for graphs
    (``visu_tool='plot'``) or of ``TikzPicture`` method (``visu_tool='tikz'``). 
        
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
    
        sage: t = visualization_graph_and_tree_modular_version(G,T,visu_tool='tikz')
        sage: t
        \documentclass[tikz]{standalone}
        \standaloneconfig{border=4mm}
        \begin{document}
        %
        \begin{tikzpicture}[>=latex,line join=bevel,]
        %%
        \node (node_0) at (153.14bp,286.5bp) [draw,color=green!60!black,draw=none] {$0$};
          \node (node_5) at (87.143bp,218.5bp) [draw,draw=none] {$5$};
        ---
        45 lines not printed (3285 characters in total).
        Use print to see the full content.
        ---
        %
        %
        %
        %
        \end{tikzpicture}
        \end{document}
        sage: # possible commands: print(t), t.png(), t.tex(), t.pdf()

    
    """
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
        G.plot(save_pos = True)
        positions = G.get_pos()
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
#    
    elif visu_tool == 'tikz':
#
        HF = FinitelyGeneratedSubgroup.from_digraph(G)
        latex_representation = HF.show_Stallings_graph(alphabet_type = '123', visu_tool='tikz')
        from sage.misc.latex_standalone import TikzPicture
        latex_string = latex_representation.content()
        latex_lines = latex_string.splitlines()
        latex_lines[2] = latex_lines[2].replace('draw,','draw,color=green!60!black,')
        for i in range(len(latex_lines)):
            if latex_lines[i].endswith('node {$a_1$};') or latex_lines[i].endswith('node {$a_2$};'):
                # line i specifies an 1- or a 2- edge label
                essayer_edge = True
                j = i-1
                while essayer_edge:
                    if latex_lines[j].find('black') > 0:
                        essayer_edge = False
                    else:
                        j = j-1
                # line j specifies the nodes between which that edge is drawn
                # retrieve start and end vertices
                # string_start_v is the string that starts with latex_lines[j][23] and ends at the character before
                # a closing parenthesis.
                string_start_v = latex_lines[j][25]
                x = 26
                while latex_lines[j][x] != ')':
                    string_start_v = string_start_v + latex_lines[j][x]
                    x = x+1
                start_v = int(string_start_v)
                # string_end_v is the string that ends with latex_lines[j][-3] and starts after the preceding
                # underscore
                string_end_v = latex_lines[j][-3]
                x = -4
                while latex_lines[j][x] != '_':
                    string_end_v = latex_lines[j][x] + string_end_v
                    x = x-1
                end_v = int(string_end_v)
                if latex_lines[i][-4] == '2':
                    if (start_v,end_v) in ETb:
                        latex_lines[j] = latex_lines[j].replace('black,->','blue,-latex,dashed')
                    else:
                        latex_lines[j] = latex_lines[j].replace('black,->','blue,-latex')
#                    latex_lines[j] = latex_lines[j].replace('black','blue')
#                    if (start_v,end_v) in ETb:
#                        latex_lines[j] = latex_lines[j].replace('->','.>')
        #            
                elif latex_lines[i][-4] == '1' and start_v <= end_v:
                    if (start_v,end_v) in ETa:
                        latex_lines[j] = latex_lines[j].replace('black,->','red,-,dashed')
                    else:
                        latex_lines[j] = latex_lines[j].replace('black,->','red,-')
#                    latex_lines[j] = latex_lines[j].replace('black','red')
                elif latex_lines[i][-4] == '1' and start_v > end_v:
                    latex_lines[j] = '%'
                latex_lines[i] = '%'
        new_latex_representation = str('%')
        for string in latex_lines:
            new_latex_representation = new_latex_representation + '\n' + string
        return TikzPicture(new_latex_representation, standalone_config=["border=4mm"])



##########################
### about bases ##########
##########################

def spanning_tree_and_paths_modular_version(G,root=0):
    r"""
    Return a spanning tree `T` of the ``DiGraph`` `G` containing two edges of each `b`-triangle, a list of the leaves of `T`,
    and shortest paths in `T`, from the root to each vertex.
    
    `G` is expected to be the Stallings graph of a subgroup of the modular group.
    
    INPUT:

        - ``G`` -- ``DiGraph``
        
        - ``root`` -- `integer

    OUTPUT: 

        - a triple consisting of a ``DiGraph``, a list and a dictionary

    EXAMPLES::
    
        sage: from stallings_graphs import FGSubgroup_of_modular
        sage: from stallings_graphs.modular_misc import visualization_graph_and_tree_modular_version
        sage: from stallings_graphs.modular_misc import spanning_tree_and_paths_modular_version
        sage: L = ['Babab','aBababa','babaBa']
        sage: H = FGSubgroup_of_modular.from_generators(L)
        sage: G = H.stallings_graph()
        sage: T,list_of_leaves,path_in_tree = spanning_tree_and_paths_modular_version(G)
        sage: T
        Multi-digraph on 10 vertices
        
    ::
        
        sage: list_of_leaves
        [3, 7, 2, 6]
        
    ::
        
        sage: path_in_tree
        {0: word: ,
         1: word: B,
         2: word: Ba,
         3: word: aBa,
         4: word: aB,
         5: word: a,
         6: word: b,
         7: word: abaB,
         8: word: aba,
         9: word: ab}        
    
    """
    #
    visited_vertices = set()
    visited_vertices.add(root)
    visited_edges = []
    to_be_handled = [root]
    list_of_leaves = []
    path_in_tree = {}
    path_in_tree[root] = Word()
    #
    # new attempt in DFS, prioritizing b and B neighbors in global graph G
    while to_be_handled:
        v = to_be_handled.pop()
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



