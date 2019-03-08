# -*- coding: utf-8 -*-
r"""
Methods used by the class FinitelyGeneratedSubgroup.

These methods deal with words and automata in the context of group theory.

A word is a string of characters from either a numerical or an alphabetical set
of letters: alphabet_type='123' or 'abc'

alphabet_type='123': The positive letters form an interval [1,r]. Their inverses (aka
negative letters) are the corresponding negative integers. The symmetrized
alphabet is the union of positive and negative letters (zero is NOT a letter).
The rank of a word is the maximal absolute value of a letter occurring in the word.
When represented in a (say LaTeX) file (.tex, .pdf), the letters are written
$a_i$.

alphabet_type='abc': positive letters are lower case (at most 26 letters, a:z)
and their inverses are the corresponding upper case letters (A:Z).

Automata are DiGraphs whose labels are positive letters (always numerical).
When they are represented in a (say LaTeX) file (.tex, .pdf),
alphabet_type='abc' leads to edge labels in (a:z) and alphabet_type='123' leads
to edge labels of the form $a_i$.

Contains functions to
- translate a word from one alphabet_type to the other and vice versa
- test whether a word of alphabet_type '123' is (freely) reduced or
cyclically reduced
- freely reduce a word of alphabet_type '123'
- computes the cyclic reduction of a word of alphabet_type '123'
- produce a random word of alphabet_type '123' of given length on a
given alphabet (given positive integer r)
- computes the bouquet of a list of Words (of alphabet_type '123' or 'abc')
- extracts from a DiGraph the list of transitions, determines whether it is
deterministic and in that case, computes the transition function
- extracts from a folded DiGraph the corresponding tuples of partial injections
- shows a rooted DiGraph (using plot), with the root in a different color
(interesting only for smallish graphs)
- modifies a rooted DiGraph to be visualized using TikzPicture with alphabet
type '123' or 'abc'
- folds a DiGraph, using Nicholas Touikan's algorithm (Intern. J. of Algebra
and Computation, 2006)
 - compute a spanning tree
 - prune a graph, relabel its vertices, normalize its vertex set (so it is [0..n])
 - permutes the labels of two vertices (for conjugacy)
 - computes the fiber product of two DiGraphs
 - computes the cyclic reduction of a DiGraph (for conjugacy)

EXAMPLES::

    sage: from stallings_graphs.about_words import random_reduced_word
    sage: L = ['aBABBaaaab', 'BBAbbABABA', 'bbAbAbaabb']
    sage: from stallings_graphs.about_words import NT_fold, bouquet
    sage: G = bouquet(L, alphabet_type='abc')
    sage: GG = NT_fold(G)
    sage: GG
    Looped multi-digraph on 23 vertices


AUTHOR:

- Pascal WEIL (2018-06-09): initial version
  CNRS, Univ. Bordeaux, LaBRI <pascal.weil@cnrs.fr>

"""

from sage.misc.prandom import randint
from sage.combinat.words.word import Word
from sage.graphs.digraph import DiGraph
from sage.sets.disjoint_set import DisjointSet
from sage.misc.latex import LatexExpr
#
from partial_injections import PartialInjection


##############################
### Letters and alphabets ###
##############################


def positive_letters(r):
    r"""
    Return the set of positive (numerical) letters up to `r`.
    
    `r` is expected to be positive.
    
    INPUT:

        - ``r`` -- integer

    OUTPUT:

        - the list `range(r)`
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import positive_letters
        sage: positive_letters(6)
        [1, 2, 3, 4, 5, 6]

    """
    return range(1,r + 1)

def negative_letters(r):
    r"""
    Return the set of negative (numerical) letters up to `-r`.
    
    `r` is expected to be positive.
    
    INPUT:

        - ``r`` -- integer

    OUTPUT:

        - the list of integers from `-1`to `-r`
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import negative_letters
        sage: negative_letters(6)
        [-1, -2, -3, -4, -5, -6]

    """
    return range(-1,-r-1,-1)

def symmetric_alphabet(r):
    r"""
    Return the full symmetric (numerical) alphabet.
    
    `r` is expected to be positive.
    
    INPUT:

        - ``r`` -- integer

    OUTPUT:

        - the list of integers from `1` to `r` and from `-1`to `-r`
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import symmetric_alphabet
        sage: symmetric_alphabet(6)
        [1, 2, 3, 4, 5, 6, -1, -2, -3, -4, -5, -6]
    
    """
    L = positive_letters(r)
    L.extend(negative_letters(r))
    return L

def inverse_letter(i):
    r"""
    Return the inverse of this (numerical) letter.
    
    `i` is expected to be a non-zero integer.
    
    INPUT:

        - ``i`` -- integer

    OUTPUT:

        - integer
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import inverse_letter
        sage: inverse_letter(3)
        -3
        sage: inverse_letter(-4)
        4
        
    """
    return -i

def positive_value(i):
    r"""
    Return the positive value of a (numerical) letter.
    
    `i` is expected to be a non-zero integer.
    
    INPUT:

        - ``i`` -- integer

    OUTPUT:

        - integer
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import positive_value
        sage: positive_value(3)
        3
        sage: positive_value(-4)
        4

    """
    if i < 0:
        return inverse_letter(i)
    else:
        return i

def translate_character_to_numeric(x):
    r"""
    Return the numeric equivalent of a character in a:z or A:Z.
    
    `x` is expected to be a character in a:z or A:Z. The numeric equivalent is
    1-26 for a-z and the opposite for A:Z.
    
    INPUT:

        - ``x`` -- character

    OUTPUT:

        - integer
            
    EXAMPLES::

        sage: from stallings_graphs.about_words import translate_character_to_numeric
        sage: translate_character_to_numeric('b')
        2
        sage: translate_character_to_numeric('D')
        -4

    """
    if ord(x) in range(65,91):
        return -(ord(x) - 64)
    elif ord(x) in range(97,123):
        return ord(x) - 96
    else:
        raise ValueError('the argument must be a letter in a:z or A:Z')

def translate_numeric_to_character(x):
    r"""
    Return the character equivalent of a numerical letter.
    
    `x` is expected to be a non-zero integer in the interval `[-26;26]`. A
    ValueError is raised otherwise. The numeric equivalent is a lower case character
    if `x > 0` and an upper case character otherwise.
    
    INPUT:

        - ``x`` -- integer

    OUTPUT:

        - character
            
    EXAMPLES::

        sage: from stallings_graphs.about_words import translate_numeric_to_character
        sage: translate_numeric_to_character(16)
        'p'
        sage: translate_numeric_to_character(-10)
        'J'
    
    """
    if x in range(-26,0):
        return chr(- x + 64)
    elif x in range(1,27):
        return chr(x + 96)
    else:
        raise ValueError('the argument must be a non-zero integer between -26 and 26')

def alphabetic_inverse(x):
    r"""
    Return the inverse of an alphabetic letter.
    
    `x` is expected to be a character in a:z or A:Z. Taking the inverse toggles between
    upper and lower case letters.
    
    INPUT:

        - ``x`` -- character

    OUTPUT:

        - character
                
    EXAMPLES::

        sage: from stallings_graphs.about_words import alphabetic_inverse
        sage: alphabetic_inverse('b')
        'B'
        sage: alphabetic_inverse('D')
        'd'
        
    """
    return translate_numeric_to_character(-translate_character_to_numeric(x))

### Words and lists of Words ###

def translate_alphabetic_Word_to_numeric(w):
    r"""
    Return the numerical equivalent of a word of `alphabet_type = 'abc'`.
    
    `w` is expected to be a Word on alphabet a:z+A:Z. The output is a Word
    on alphabet {+/-1, ..., +/-26}.
    
    INPUT:

        - ``w`` -- Word

    OUTPUT:

        - Word
                    
    EXAMPLES::

        sage: from stallings_graphs.about_words import translate_alphabetic_Word_to_numeric
        sage: translate_alphabetic_Word_to_numeric(Word('aBBaAc'))
        word: 1,-2,-2,1,-1,3
        
    """
    if len(w) == 0:
        return Word([])
    u = [translate_character_to_numeric(x) for x in w]
    return Word(u)

def translate_numeric_Word_to_alphabetic(w):
    r"""
    Return the alphabetic equivalent of a numeric word.
    
    `w` is expected to be a Word on a numerical alphabet {+/-1, ..., +/-26}. The output
    is a Word on alphabet a:z+A:Z.
    
    INPUT:

        - ``w`` -- Word

    OUTPUT:

        - Word
    
    EXAMPLES::

        sage: from stallings_graphs.about_words import translate_numeric_Word_to_alphabetic
        sage: translate_numeric_Word_to_alphabetic(Word([2,-1,-2,3,1,3]))
        word: bABcac
        
    """
    if len(w) == 0:
        return Word([])
    u = [translate_numeric_to_character(x) for x in w]
    return Word(u)


def is_valid_Word(w, alphabet_type='123'):
    r"""
    Return whether a Word is valid, in the sense of having a consistent alphabet.
    
    `w` is expected to be a Word. It is valid if all its letters are non-zero integers
    if ``alphabet_type='123'``; or are in a:z+A:Z if ``alphabet_type='abc'``.
    
    INPUT:

        - ``w`` -- Word
        - ``alphabet_type`` -- string, which must be either 'abc' or '123'

    OUTPUT:

        - boolean
    
    EXAMPLES::

        sage: from stallings_graphs.about_words import is_valid_Word
        sage: w = Word([2,-1,-2,3,1,3])
        sage: is_valid_Word(w)
        True
        
        ::
        
        sage: is_valid_Word(Word('bABcac'), alphabet_type='abc')
        True
        
        ::
        
        sage: is_valid_Word(Word([2,-1,-2,0,1,3]))
        False
        
    """
    from sage.rings.integer_ring import ZZ
    if (alphabet_type != '123') and (alphabet_type != 'abc'):
        raise ValueError('the second argument is neither "123" nor "abc".')
    if len(w) == 0:
        return True
    if alphabet_type == '123':
        return all((x in ZZ and x != 0) for x in w)
    L = range(65,91) + range(97,123)
    return all(isinstance(x,str) for x in w) and all(ord(x) in L for x in w)

def is_valid_list_of_Words(L,alphabet_type='123'):
    r"""
    Return whether a list of Words is valid, in the sense of the is_valid_Word method.
    
    `L` is expected to be a list of Words. It is valid if all its components satisfy
    is_valid_Word.
    
    INPUT:

        - ``L`` -- List
        - ``alphabet_type`` -- string, which must be either 'abc' or '123'

    OUTPUT:

        - boolean
        
    EXAMPLES::

        sage: from stallings_graphs.about_words import is_valid_list_of_Words
        sage: L = [Word([2,-1,-2,3,1,3]), Word([1,2,-3,1,-1])]
        sage: is_valid_list_of_Words(L)
        True
        sage: L = [Word('bABcac'),'abcBA','baaCB']
        sage: is_valid_list_of_Words(L, alphabet_type='abc')
        True
        
    """
    if (alphabet_type != '123') and (alphabet_type != 'abc'):
        raise ValueError('the second argument is neither "123" nor "abc".')
    return all(is_valid_Word(w, alphabet_type) for w in L)
        

def group_inverse(w,alphabet_type='123',check=False):
    r"""
    Return the (free group) inverse of a word.
    
    `w` is expected to be a Word on a numerical or letter alphabet, depending on the value
    of ``alphabet_type``. Its inverse is obtained in reading `w` in reverse order and replacing
    each letter by its inverse. If ``check`` is set to ``True``, is_valid_Word is run on `w`.
    
    INPUT:

        - ``w`` -- Word
        - ``alphabet_type`` -- string, which must be either 'abc' or '123'

    OUTPUT:

        - Word
            
    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import group_inverse
        sage: w = Word([3,1,-9,-2,5])
        sage: group_inverse(w)
        word: -5,2,9,-1,-3
        
        ::
        
        sage: w = Word([-1,1,2,-2])
        sage: group_inverse(w)
        word: 2,-2,-1,1
        
        ::
        
        sage: w = Word([1])
        sage: group_inverse(w)
        word: -1
        
        ::
        
        sage: w = Word()
        sage: group_inverse(w)
        word: 
        
    """
    if check == True:
        if not(is_valid_Word(w,alphabet_type)):
            raise ValueError('the first argument is not a valid Word of the given alphabet_type')
    if alphabet_type == 'abc':
        w1 = translate_alphabetic_Word_to_numeric(w)
    else:
        w1 = w
    v = [inverse_letter(x) for x in w1]
    v.reverse()
    v1 = Word(v)
    if alphabet_type == 'abc':
        v1 = translate_numeric_Word_to_alphabetic(v1)
    return v1


def rank(w,check=False):
    r"""
    Return the least rank of a free group containing this Word.
    
    `w` is expected to be a Word on a numerical alphabet. The least rank of a free group
    containing `w`is the max of the positive values of its letters. If ``check`` is ``True``,
    ``is_valid_Word(w,alphabet_type='123')`` is run.
    
    INPUT:

        - ``w`` -- Word
        - ``alphabet_type`` -- string, which must be either 'abc' or '123'

    OUTPUT:

        - integer
                
    EXAMPLES ::
        sage: from stallings_graphs.about_words import rank
        sage: w = Word([3,1,-2,-2,5,-3])
        sage: rank(w)
        5
        
    """
    if check == True:
        if not(is_valid_Word(w,alphabet_type='123')):
            raise ValueError('the argument is not a valid (numerical) Word: probably contains 0, which is not a letter, or is of type "abc".')
    if len(w) == 0:
        return 0
    else:
        return max([positive_value(x) for x in w])


def is_reduced(w,check=False):
    r"""
    Return whether this word is a reduced.
    
    `w` is expected to be a Word on a numerical alphabet. A word `w` is reduced (in the
    group-theoretic sense) if it does not contain consecutive letters which are
    mutually inverse. The option ``check`` verifies whether `w` is a valid Word.
    
    INPUT:

        - ``w`` -- Word
        - ``check`` -- boolean

    OUTPUT:

        - boolean
                
    EXAMPLES ::
        sage: from stallings_graphs.about_words import is_reduced
        sage: w = Word([3,1,-2,-2,5,-3])
        sage: is_reduced(w)
        True
        
        ::
        
        sage: u = Word([3,1,-2,2,5,-3])
        sage: is_reduced(u)
        False
        
    """
    if check == True:
        if not(is_valid_Word(w,alphabet_type='123')):
            raise ValueError('the argument is not a valid (numerical) Word: probably contains 0, which is not a letter')
    if len(w) < 2:
        return True
    else:
        return all(inverse_letter(w[i]) != w[i+1] for i in range(len(w) - 1))


def free_group_reduction(w,check=False):
    r"""
    Return the reduced word that is equivalent to this word.
    
    `w` is expected to be a Word on a numerical alphabet. The option ``check = True``
    verifies that it is the case. The reduced word equivalent to a word `w` is obtained
    from `w` by repeatedly deleting pairs of consecutive letters which are mutually
    inverse.
    
    INPUT:

        - ``w`` -- Word
        - ``check`` -- boolean

    OUTPUT:

        - Word
                
    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import free_group_reduction
        sage: w = Word([3,1,-2,-2,2,1,-1,2,5,-3])
        sage: free_group_reduction(w)
        word: 3,1,5,-3
    
    ALGORITHM:
    
    This method implements the classical algorithm, based on the usage of a pushdown
    automaton.
            
    """
    if check == True:
        if not(is_valid_Word(w,alphabet_type='123')):
            raise ValueError('the argument is not a valid (numerical) Word: probably contains 0, which is not a letter')
    if len(w) < 2:
        return w
    else:
        stack = []
        for i in range(len(w)):
            if stack == []:
                stack.append(w[i])
            elif stack[-1] != inverse_letter(w[i]):
                stack.append(w[i])
            else:
                stack = stack[:-1]
        return Word(stack)

                
def is_cyclically_reduced(w,check=False):
    r"""
    Return whether this word is cyclically reduced.
    
    `w` is expected to be a Word on a numerical alphabet. The option ``check`` verifies
    that it is the case. A word is cyclically reduced if it is reduced and its first and
    last letters are not mutually inverse.
    
    INPUT:

        - ``w`` -- Word
        - ``check`` -- boolean

    OUTPUT:

        - boolean
                
    EXAMPLES ::
        sage: from stallings_graphs.about_words import is_cyclically_reduced
        sage: w = Word([3,1,-2,-2,5,-3])
        sage: is_cyclically_reduced(w)
        False
        
        ::
        
        sage: u = Word([3,1,-2,-2,5,3])
        sage: is_cyclically_reduced(u)
        True
        
    """
    if check == True:
        if not(is_valid_Word(w,alphabet_type='123')):
            raise ValueError('the argument is not a valid (numerical) Word. Common mistake: it contains 0, which is not a letter')
    if len(w) < 2:
        return True
    else:
        return is_reduced(w) and inverse_letter(w[0]) != w[-1]


def cyclic_reduction_of_a_word(u):
    r"""
    Return the elements of the cyclically reduced decomposition of this word.
    
    `u` is expected to be a Word on a numerical alphabet. The cyclically reduced
    decomposition of `u` is the pair of Words `(v,w)` such that `v` is cyclically reduced
    and `u = w^{-1}vw`.

    INPUT:

        - ``w`` -- Word
        - ``check`` -- boolean

    OUTPUT:

        - Word
                
    EXAMPLES ::

        sage: from stallings_graphs.about_words import cyclic_reduction_of_a_word
        sage: u = Word([1,-2,-2,-1,1])
        sage: cyclic_reduction_of_a_word(u)
        (word: 1,-2,-2, word: )

    ::

        sage: u = Word([1,-2,1,-2,1,2,-1])
        sage: cyclic_reduction_of_a_word(u)
        (word: 1,-2,1, word: 2,-1)

    ::

        sage: u = Word([1,-2,1,-1,1])
        sage: cyclic_reduction_of_a_word(u)
        (word: 1,-2,1, word: )

    ::

        sage: u = Word([1,2,-2,-1,2,2,1,-1,-2])
        sage: cyclic_reduction_of_a_word(u)
        (word: 2, word: )

    ::

        sage: u = Word()
        sage: cyclic_reduction_of_a_word(u)
        (word: , word: )

    """
    v = free_group_reduction(u)
    if len(v) <= 1:
        return (v,Word())
    w = Word()
    while v[0] == inverse_letter(v[-1]):
        w = Word([v[-1]]) + w
        v = v[1:-1]
    return (v,w)


def random_letter(r):
    r"""
    Return a random letter in the symmetric alphabet of this size.
    
    `r` is expected to be a positive integer. The symmetric alphabet of size `r`
    is the set of non-zero integer between `-r` and `r`. The probability distribution is
    uniform.
    
    INPUT:

        - ``r`` -- Integer

    OUTPUT:

        - Integer
                
    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import random_letter
        sage: random_letter(4)   # random
        2
        
    """
    a = randint(0,2 * r - 1)
    return symmetric_alphabet(r)[a]

def random_word(n,r):
    r"""
    Return a random word of length `n` in the symmetric alphabet of size `r`.
    
    `n` is expected to be a non-negative integer and `r` is expected to be a positive
    integer. The word produced on the symmetric alphabet of size `r` is not necessarily
    reduced. The probability distribution is uniform.
    
    INPUT:

        - ``n`` -- Integer
        - ``r`` -- Integer

    OUTPUT:

        - Word
                
    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import random_word
        sage: random_word(4,5)   # random
        Word([2,-1,3,-4,-1])
        
    """
    if n == 0:
        return []
    else:
        return Word([random_letter(r) for _ in range(n)])

def random_reduced_word(n,r):
    r"""
    Return a random reduced word of length `n` in the symmetric alphabet of size `r`.
    
    `n` is expected to be a non-negative integer and `r` is expected to be a positive
    integer. A word is reduced if it does not contain consecutive letters which are mutually
    inverse. The probability distribution is uniform.
    
    INPUT:

        - ``n`` -- Integer
        - ``r`` -- Integer

    OUTPUT:

        - Word
                
    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import random_reduced_word
        sage: random_reduced_word(4,5)   # random
        Word([2,-1,3,-4,-1])
    

    """
    if n == 0:
        return []
    else:
        v = [random_letter(r)]
        for i in range(1,n):
            k = symmetric_alphabet(r).index(inverse_letter(v[-1]))
            x = randint(0,2 * r - 2)
            if x < k:
                v.append(symmetric_alphabet(r)[x])
            else:
                v.append(symmetric_alphabet(r)[x + 1])
    return Word(v)

##############################
### Automata ###
##############################

def bouquet(list_of_Words, alphabet_type='123', check=False):
    r"""
    Return the bouquet of loops labeled by this list of words.
    
    `list_of_Words` is expected to be a List of Words on a symmetric alphabet which is
    numerical (``alphabet_type = '123'``) or consists of letters (``alphabet_type = 'abc'``).
    The option ``check = True`` verifies that this argument is a valid list of Words over the
    given ``alphabet_type``.
    The bouquet in question is a DiGraph with vertex set of the form [0..n], where every
    word in `list_of_Words` labels a loop at vertex 0. The edges are labeled by letters from
    the symmetric alphabet.
    
    INPUT:

        - ``list_of_Words`` -- List of Words
        - ``alphabet_type`` -- string, which is either `123` or `abc`
        - ``check`` -- boolean

    OUTPUT:

        - DiGraph
                
    EXAMPLES::

        sage: from stallings_graphs.about_words import bouquet, transitions
        sage: L = [[4,1,1,-4], [-4, -2, -1, 2, -1],[4]]
        sage: G = bouquet(L)
        sage: G
        Looped multi-digraph on 8 vertices
        
    """
    if check:
        if not is_valid_list_of_Words(list_of_Words,alphabet_type):
            raise ValueError('the first argument is not a valid list of words, with respect to the alphabet type.')
    if alphabet_type == 'abc':
        new_list_of_Words = [translate_alphabetic_Word_to_numeric(w) for w in list_of_Words]
    else:
        new_list_of_Words = list_of_Words
    edge_list = []
    m = 0
    for u in new_list_of_Words:
        new_edge_list = []
        if len(u) == 1:
            new_edge_list.append([0,0,u[0]])
        elif len(u) > 1:
            if u[0] > 0:
                new_edge_list.append([0,m + 1,u[0]])
            else:
                new_edge_list.append([m + 1,0,inverse_letter(u[0])])
            for i in range(1,len(u) - 1):
                if u[i] > 0:
                    new_edge_list.append([m + i,m + i + 1,u[i]])            
                else:
                    new_edge_list.append([m + i + 1,m + i,inverse_letter(u[i])])
            if u[-1] >0:
                new_edge_list.append([m + len(u) - 1,0,u[-1]])
            else:
                new_edge_list.append([0, m + len(u) - 1,inverse_letter(u[-1])])
        edge_list.extend(new_edge_list)
        m = m + len(u) - 1
    
    vertex_list = range(m + 1)

    G = DiGraph([vertex_list, edge_list], format='vertices_and_edges',
                loops=True, multiedges=True)
    return G 

def transitions(digr):
    r"""
    Return a dictionary of the transitions (edges) of this DiGraph, organized by edge labels.
    
    ``digr`` is expected to be a DiGraph, with labeled edges and with vertex set of
    the form range(n). The dictionary returned maps each edge label to a List of sets:
    the image of edge label `x` is a list indexed by the vertex set, where
    the `v`-entry is the set of end vertices of `x`-labeled edges out of `v`, or
    is None if that set is empty.
    
    INPUT:

        - ``digr`` -- DiGraph

    OUTPUT:

        - dictionary
                
    EXAMPLES::

        sage: from stallings_graphs.about_words import bouquet, transitions
        sage: L = [[4,1,1,-4], [-4, -2, -1, 2, -1]]
        sage: G = bouquet(L)
        sage: transitions(G)
        {1: [{7}, {2}, {3}, None, None, None, {5}, None],
         2: [None, None, None, None, None, {4}, {7}, None],
         4: [{1, 3}, None, None, None, {0}, None, None, None]}
    """
    alphabet = set()
    for x in digr.edge_labels():
        alphabet.add(x)
    emptyset = set()
    transitions_dict = {}
    for x in alphabet:
        transitions_dict[x] = [set() for _ in digr.vertices()]
    for e in digr.edges():
        transitions_dict[e[2]][e[0]].add(e[1])
    for x in alphabet:
        for v in digr.vertices():
            if len(transitions_dict[x][v]) == 0:
                transitions_dict[x][v] = None
    return transitions_dict

def is_deterministic(digr):
    r"""
    Return whether this DiGraph is deterministic.
    
    ``digr`` is expected to be a DiGraph with labeled edges and with vertex set of
    the form range(n). It is said to be deterministic if for each vertex `v` and each
    label `a`, there is at most one `a`-labeled edge out of `v`.
    Produces a boolean
    
    INPUT:

        - ``digr`` -- DiGraph

    OUTPUT:

        - boolean
                
    EXAMPLES ::
        
        sage: from stallings_graphs.about_words import bouquet, is_deterministic
        sage: L = [[3,1,1,-3], [-3, -2, -1, 2, -1]]
        sage: digr = bouquet(L)
        sage: is_deterministic(digr)
        False
    """
    determin = True
    for L in transitions(digr).values():
        for x in L:
            if x != None and len(x) > 1:
                determin = False
    return determin
    
def transition_function(digr):
    r"""
    Return a dictionary of the transitions (edges) of this graph.
    
    ``digr`` is expected to be a deterministic DiGraph, with edge labels
    positive integers. Returns a dictionary {edge labels} --> {list of 'vertices or None'}:
    the image of edge label `a` is a list indexed by the vertex set, where
    the `v`-entry is None if one cannot read `a` from `v`, and the result of the
    `a`-transition from `v` otherwise. Whether ``digr`` is verified by this
    method, a ValueError is raised otherwise.
    
    INPUT:

        - ``digr`` -- DiGraph

    OUTPUT:

        - dictionary
                
    EXAMPLES ::

        sage: from stallings_graphs.about_words import bouquet, transition_function
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[-1,2,-3,-3,1]]
        sage: digr = bouquet(L)
        sage: transition_function(digr)
        {1: [5, 2, None, None, 3, None, None, 6, 9, None, 0, None, None, 0],
         2: [None, None, None, 2, None, 6, None, None, 7, 0, 11, None, None, None],
         3: [1, None, None, None, 0, None, None, None, None, None, None, None, 11, 12]}
         """
    D = transitions(digr)
    E = {}
    if not is_deterministic(digr):
        raise ValueError('the argument is not a deterministic DiGraph')
    else:
        for a in D.keys():
            M = [None for _ in D[a]]
            for i,x in enumerate(D[a]):
                if x != None:
                    M[i] = x.pop()
            E[a] = M
    return E

def DiGraph_to_list_of_PartialInjection(G):
    r"""
    Return the list of partial injections on the set of vertices of this graph.
    
    ``G`` is expected to be a folded DiGraph with edge labels in `[1..r]` and 
    vertex set `[0..n-1]` (`r` and `n` not given). Folded means that the graph
    is deterministic and co-deterministic or, equivalently, that every edge label
    defines a partial injection on the vertex set. The list returned has size `r`, and
    represents the partial injections (from the class PartialInjection) induced
    by edge labels `1, 2, ..., r`, respectively.
    
    INPUT:

        - ``G`` -- DiGraph

    OUTPUT:

        - List of lists
                
    EXAMPLES ::
    
        sage: from stallings_graphs import PartialInjection
        sage: from stallings_graphs.about_words import bouquet, NT_fold, DiGraph_to_list_of_PartialInjection
        sage: from stallings_graphs import PartialInjection
        sage: L = [[3,1,-2,-1,-3],[-1,2,-1,-2,1,2],[3,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: GG = NT_fold(G)
        sage: DiGraph_to_list_of_PartialInjection(GG)
        [A partial injection of size 10, whose domain has size 4,
         A partial injection of size 10, whose domain has size 5,
         A partial injection of size 10, whose domain has size 3]
    
    """
    if G.edges():
        r = max(G.edge_labels())
    else:
        r = 0
    n = len(G.vertices())
    pinj = [[] for _ in range(r)]
    for a in range(r):
        pinj[a] = [None for _ in range(n)]
    for (p,q,i) in G.edges():
        pinj[i - 1][p] = q
    pinj = [PartialInjection(x) for x in pinj]
    return pinj

def image_of_word(G,w,qinitial=0,trace=False):
    r"""
    Return the vertex reached after reading this word in this graph (None if it cannot be read).
    
    ``G`` is expected to be a DiGraph whose edges are labeled deterministically and
    codeterministically (folded DiGraph) by a numerical alphabet (typically, G is a Stallings
    graph) [not verified], ``w`` is a Word on a numerical alphabet and ``qinitial``
    is a vertex of `G`. If one can read `w` from `qinitial` in `G`, the output is the vertex
    reached. If one cannot, the output is `None`. The option ``trace=True`` documents
    the situation if `w` cannot be read in `G`: the output is the triple
    `(None, length_read, last_vertex_visited)` where `length_read` is the length of the longest
    prefix `u` of `w` which can be read in `G` starting at `qinitial` and `last_vertex_visited`
    is the vertex reached after reading `u`.
    
    INPUT:

        - ``G`` -- DiGraph
        - ``w`` -- Word
        - ``qinitial`` -- integer (state of ``G``)
        - ``trace`` -- boolean

    OUTPUT: if `trace=False`

        - integer or `None`

    if `trace=True`, a triple consisting of
        
        - an integer or None
        - an integer
        - an integer

    EXAMPLES ::

        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_words import image_of_word
        sage: L = ['ab','ba', 'aBaa']
        sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type = 'abc')
        sage: G = H.stallings_graph()
        sage: w = Word([1,-2,1,-1,1])
        sage: image_of_word(G,w, qinitial = 0,trace = True)
        (2, 5, 2)

    ::

        sage: image_of_word(G,w)
        2

    ::

        sage: ww = Word([1,2,-1,-2])
        sage: image_of_word(G,ww)
        0

    ::

        sage: w = Word([2,2,-1])
        sage: image_of_word(G,w, qinitial = 0,trace = True)
        (None, 1, 2)

    ::

        sage: image_of_word(G,w) is None
        True

    ::

        sage: w = Word()
        sage: image_of_word(G,w, qinitial = 0,trace = True)
        (0, 0, 0)

    ::

        sage: H = FinitelyGeneratedSubgroup([])
        sage: G = H.stallings_graph()
        sage: w = Word([2,2,-1])
        sage: image_of_word(G,w, qinitial = 0,trace = True)
        (None, 0, 0)

    ::

        sage: w = Word()
        sage: image_of_word(G,w, qinitial = 0,trace = True)
        (0, 0, 0)

    """
    PI = transition_function(G)
    if not PI:
        if len(w) == 0:
            return (qinitial, 0, qinitial) if trace else qinitial
        else:
            return (None, 0, qinitial) if trace else None
    # now if prePI is not the empty list
    for a in range(1,rank(w)+1):
        if a not in PI.keys():
            PI[a] = [None for _ in G.vertices()]
    PIinv = {}
    for a in PI.keys():
        pinj1 = PartialInjection(PI[a])
        pinj2 = pinj1.inverse_partial_injection()        
        PIinv[a] = pinj2._list_of_images
    q = qinitial
    length_read = 0
    last_vertex_visited = qinitial
    for a in w:
        if a > 0:
            nextq = PI[a][q]
        elif a < 0:
            nextq = PIinv[-a][q]
        else:
            raise ValueError('the word w contains 0, an illegal character')
        if nextq == None:
            return (None, length_read, last_vertex_visited) if trace else None
        else:
            q = nextq
            last_vertex_visited = q
            length_read += 1
    return (q, len(w), q) if trace else q




##############################
### Showing an automaton
##############################

def prepare4visualization_graph(G,alphabet_type='abc',visu_tool='tikz'):
    r"""
    Return a DiGraph ready for visualization, with good looking edge labels.
    
    ``G`` is expected to be a DiGraph with numerical edge labels. The value of
    ``alphabet_type`` decides whether these labels will appear as `a_1,...,a_r`
    (``alphabet_type='123'``) or as `a,b,c,...,z` (``alphabet_type='abc'``)`.
    ``visu_tool`` determines the appropriate format to deal with
    the ``plot`` method for graphs (``visu_tool='plot'``) or for Sébastien Labbé's
    ``TikzPicture`` method (``visu_tool='tikz'``). 
        
    INPUT:

        - ``G`` -- DiGraph
        - ``alphabet_type`` -- string, which can be either `abc` or `123`
        - ``visu_tool`` -- string, which can be either `plot` or `tikz`

    OUTPUT: 

        - DiGraph

    EXAMPLES::
    
        sage: from stallings_graphs.about_words import prepare4visualization_graph, bouquet, NT_fold, show_rooted_graph
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: GG = NT_fold(G)
        sage: GGG = prepare4visualization_graph(GG,alphabet_type='abc',visu_tool='plot')
        sage: show_rooted_graph(GGG,0)
        Graphics object consisting of 41 graphics primitives
        
    ::
    
        sage: GGG = prepare4visualization_graph(GG,alphabet_type='abc',visu_tool='tikz')
        sage: from slabbe import TikzPicture
        sage: t = TikzPicture.from_graph(GGG, merge_multiedges=False, edge_labels=True, color_by_label=False, prog='dot')
        sage: t.tex()         # not tested
        sage: t.pdf()         # not tested
        sage: t.png()         # not tested
    
    TESTS:

    Dear User, we made sure that production of images works::
    
        sage: _ = t.tex()
        sage: _ = t.pdf(view=False)
        sage: _ = t.png(view=False)
    
    """
    if alphabet_type == '123':
        if visu_tool == 'plot':
            edges = [(a,b,'$a_{}$'.format(c)) for (a,b,c) in G.edges()]
        elif visu_tool == 'tikz':
            edges = [(a,b,LatexExpr('a_{}'.format(c))) for (a,b,c) in G.edges()]
        else:
            raise ValueError('the 3rd argument must be "plot" or "tikz"')
    elif alphabet_type == 'abc':
        if visu_tool == 'plot':
            edges = [(a,b,translate_numeric_to_character(c)) for (a,b,c) in G.edges()]
        elif visu_tool == 'tikz':
            edges = [(a,b,LatexExpr(translate_numeric_to_character(c))) for (a,b,c) in G.edges()]
        else:
            raise ValueError('the 3rd argument must be "plot" or "tikz"')
    else:
        raise ValueError('the 2rd argument must be "123" or "abc"')
    return DiGraph([G.vertices(),edges], format='vertices_and_edges', loops=True, multiedges=True)

def show_rooted_graph(G,base_vertex=0):
    r"""
    Show this rooted graph, emphasizing its base vertex, using the ``plot`` method.
    
    ``G`` is expected to be a DiGraph with at least one vertex, with a distinguished
    ``base_vertex``. The ``graph.plot`` function is used to show ``G``.
    The declared base_vertex is colored green, the others are colored white.
        
    INPUT:

        - ``G`` -- DiGraph
        - ``base_vertex`` -- an object which is a vertex of ``G``

    OUTPUT: 

        - A graphics object

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import show_rooted_graph, bouquet, NT_fold
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: GG = NT_fold(G)
        sage: show_rooted_graph(GG, base_vertex=0)
        Graphics object consisting of 41 graphics primitives

    """
    V = G.vertices()
    V.remove(base_vertex)
    return G.plot(vertex_colors = {"green" : [base_vertex], "white" : V}, edge_labels=True, spring = True)



##############################
### Folding ###
# Leads to the function NT_fold(G), which implements the folding algorithm
# (on a DiGraph with ***numerical*** edge labels) given in [Nicholas Touikan.
# Intern. J. Algebra and Computation, vol 16, 2006, pages 1031--1045].
# This algorithm is supposed to have time complexity O(n log^*n).
##############################

    
def NT_data_structures_initialization(digr):
    r"""
    Return the necessary data to initiate the folding of a labeled DiGraph.
    
    ``digr`` is expected to be a labeled DiGraph, with vertex set of the form [0..n-1]
    and edges labeled by integers in [1..r]. In this preliminary step of the folding
    algorithm, the edges of ``digr`` are organized in a dictionary of dictionaries
    and the vertices of ``digr`` are organized in a DisjointSet structure (to later use
    the union-find algorithm. The dictionary of dictionaries is a variant of the data
    structure used by Nicholas Touikan in his folding algorithm.
    
    INPUT:

        - ``digr`` -- DiGraph

    OUTPUT: 

        - A tuple consisting of a dictionary of dictionaries and a DisjointSet object

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import bouquet, NT_data_structures_initialization
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: NT_data_structures_initialization(G)
        ({{0}, {10}, {11}, {12}, {13}, {1}, {2}, {3}, {4}, {5}, {6}, {7}, {8}, {9}},
         {1: {0: [{13}, {5, 10}],
           1: [set(), {2}],
           2: [{1}, set()],
           3: [{4}, set()],
           4: [set(), {3}],
           5: [{0}, set()],
           6: [{7}, set()],
           7: [set(), {6}],
           8: [set(), {9}],
           9: [{8}, set()],
           10: [{0}, set()],
           11: [set(), set()],
           12: [set(), set()],
           13: [set(), {0}]},
          2: {0: [{9}, set()],
           1: [set(), set()],
           2: [{3}, set()],
           3: [set(), {2}],
           4: [set(), set()],
           5: [set(), {6}],
           6: [{5}, set()],
           7: [{8}, set()],
           8: [set(), {7}],
           9: [set(), {0}],
           10: [set(), {11}],
           11: [{10}, set()],
           12: [set(), set()],
           13: [set(), set()]},
          3: {0: [{4}, {1}],
           1: [{0}, set()],
           2: [set(), set()],
           3: [set(), set()],
           4: [set(), {0}],
           5: [set(), set()],
           6: [set(), set()],
           7: [set(), set()],
           8: [set(), set()],
           9: [set(), set()],
           10: [set(), set()],
           11: [{12}, set()],
           12: [{13}, {11}],
           13: [set(), {12}]}})
    
    """
    # r is the maximum (numeric) value of the edge labels of digr.
    if digr.edges():
        r = max(digr.edge_labels())
    else:
        r = 0
    # NT_vertices initially holds the partition of the vertex set of digr,
    # each in its own singleton
    NT_vertices = DisjointSet(digr.vertices())
    ### NT_rank maps every vertex to an integer, its depth in the tree
    ### underlying the DisjointSet (union-find) data structure NT_vertices
    ### NT_rank = [0 for _ in digr.vertices()]
    # NT_edge_structure is a dictionary, whose keys are the alphabet letters.
    # The i-entry is a dictionary whose keys are the vertices.
    # NT_edge_structure[i][u] is a list [incoming,outgoing], where incoming is 
    # the set of initial vertices of i-labeled edges ending at u; and
    # outgoing is the set of terminal vertices of i-labeled edges starting at u.
    NT_edge_structure = {i:{u: [set(),set()] for u in digr.vertices()} for i in positive_letters(r)}
    for e in digr.edges():
        NT_edge_structure[e[2]][e[1]][0].add(e[0])
        NT_edge_structure[e[2]][e[0]][1].add(e[1])

    return NT_vertices,NT_edge_structure

def NT_is_vertex_unfolded(v,NT_vertices,NT_edge_structure):
    r"""
    Return whether this vertex is unfolded in the given DisjointSet structure.
    
    ``v`` is expected to be an element of the vertex set `V` of a graph, ``NT_vertices``
    is a DisjointSet object based on `V` and ``NT_edge_structure`` is a dictionary of dictionaries.
    The method detects whether the root of `v` in `NT_vertices` is unfolded, that is,
    whether for some letter `i`, `NT_edge_structure[i][w][0]` or
    `NT_edge_structure[i][w][1]` has at least 2 elements --- after updating
    these sets using the `NT_vertices.find` operator.
    
    INPUT:

        - ``digr`` -- DiGraph
        - ``NT_vertices`` -- DisjointSet object
        - ``NT_edge_structure`` -- dictionary of dictionaries

    OUTPUT: 

        - boolean

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import bouquet, NT_data_structures_initialization, NT_is_vertex_unfolded
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: NT_vertices,NT_edge_structure = NT_data_structures_initialization(G)
        sage: NT_is_vertex_unfolded(0,NT_vertices,NT_edge_structure)
        True
        
        ::
        
        sage: NT_is_vertex_unfolded(2,NT_vertices,NT_edge_structure)
        False
    
    """
    answer = False
    w = NT_vertices.find(v)
    for i in NT_edge_structure.keys():
        NT_edge_structure[i][w][0] = set([NT_vertices.find(u) for u in NT_edge_structure[i][w][0]])
        NT_edge_structure[i][w][1] = set([NT_vertices.find(u) for u in NT_edge_structure[i][w][1]])
        if (len(NT_edge_structure[i][w][0]) > 1) or (len(NT_edge_structure[i][w][1]) > 1):
            answer = True
    return answer
        
def NT_initially_unfolded_construction(digr,NT_vertices,NT_edge_structure):
    r"""
    Returns the set of unfolded vertices in this DiGraph at the beginning of the folding algorithm.
    
    ``digr`` is expected to be a DiGraph, ``NT_vertices`` is a DisjointSet structure based
    on the vertices of `digr` and ``NT_edge_structure`` is a dictionary based on the edges of `digr`.
    This method is meant to be used once, when the input defining a subgroup is a NFA with
    one initial-final state. (If the DiGraph is a bouquet of freely reduced words,
    then NT_initially_unfolded could be set immediately to set([0]).)
    
    INPUT:

        - ``digr`` -- DiGraph
        - ``NT_vertices`` -- DisjointSet object
        - ``NT_edge_structure`` -- dictionary of dictionaries

    OUTPUT: 

        - set

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import bouquet, NT_data_structures_initialization, NT_initially_unfolded_construction
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: NT_vertices,NT_edge_structure = NT_data_structures_initialization(G)
        sage: NT_initially_unfolded_construction(G,NT_vertices,NT_edge_structure)
        {0}
        
    """
    NT_initially_unfolded = set()
    for v in digr.vertices():
        if NT_is_vertex_unfolded(v,NT_vertices,NT_edge_structure):
            NT_initially_unfolded.add(v)
    return NT_initially_unfolded


def NT_fold_edge(NT_vertices,NT_edge_structure,NT_unfolded,u,v1,v2):
    r"""
    Performs the crucial step of folding two edges.
    
    ``NT_vertices``, ``NT_edge_structure`` are expected to be the data structures
    (see ``NT_data_structures_initialization``) associated with a DiGraph.
    ``NT_unfolded`` is the current set of unfolded vertices, ``u`` sits in that set,
    ``v1`` and ``v2`` are distinct vertices such that, for some letter `a` (a key in
    `NT_edge_structure`), `v1` and `v2`  are both in `NT_edge_structure[a][u][0]`
    (outgoing edges) or both in `NT_edge_structure[a][u][1]` (incoming edges).
    The method returns updated versions of `NT_vertices`, `NT_edge_structure`,
    `NT_unfolded` after the `a`-labeled edges out of `u` and into `v1` and `v2` (resp.
    into `u` out of `v1` and `v2`) are merged.
    
    INPUT:

        - ``NT_vertices`` -- DisjointSet
        - ``NT_edge_structure`` -- dictionary of dictionaries
        - ``NT_unfolded`` -- set
        - ``u`` -- element
        - ``v1`` -- element
        - ``v2`` -- element

    OUTPUT: 

        - the input objects ``NT_vertices``, ``NT_edge_structure`` and ``NT_unfolded``
        are modified in place

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import bouquet, NT_data_structures_initialization, NT_initially_unfolded_construction, NT_fold_edge
        sage: L = [[3,1,-2,-1,3],[1,2,-1,-2,1,2],[1,2,-3,-3,1]]
        sage: G = bouquet(L)
        sage: NT_vertices,NT_edge_structure = NT_data_structures_initialization(G)
        sage: NT_unfolded = set([0])
        sage: NT_fold_edge(NT_vertices,NT_edge_structure,NT_unfolded,0,5,10)
        
    """
    # the vertices to be merged are in fact the roots of v1 and v2
    # in the NT_vertices DisjointSet
    r1 = NT_vertices.find(v1)
    r2 = NT_vertices.find(v2)
    NT_vertices.union(r1,r2)
    s = NT_vertices.find(r1)
    # updating the data structure by merging the incoming and outgoing sets
    # of vertices adjacent to r1 and r2, for each letter (that the purpose
    # of NT_edge_structure); removing r2 from the set of unfolded vertices
    # (in case it was there); adding r1 and u to the set of unfolded
    # vertices if they are still unfolded (note that u was noted as unfolded
    # at the start, but was popped out of that set (in function NT_fold) when
    # launching this function).
    for i in NT_edge_structure.keys():
        NT_edge_structure[i][s][0] = set(NT_vertices.find(x) for x in NT_edge_structure[i][r1][0].union(NT_edge_structure[i][r2][0]))
        NT_edge_structure[i][s][1] = set(NT_vertices.find(x) for x in NT_edge_structure[i][r1][1].union(NT_edge_structure[i][r2][1]))
    NT_unfolded.discard(r1)
    NT_unfolded.discard(r2)
    if NT_is_vertex_unfolded(s,NT_vertices,NT_edge_structure):
        NT_unfolded.add(s)
    if NT_is_vertex_unfolded(u,NT_vertices,NT_edge_structure):
        NT_unfolded.add(NT_vertices.find(u))

def NT_fold(digr):
    r"""
    Returns the folded version of this DiGraph (with base vertex 0).
    
    ``digr``is expected to be a DiGraph with vertex set of the form [0..n]. The base
    vertex after folding is still called 0. The set of vertices of the output DiGraph
    is of the form [0..n]: this is not reflecting the name of vertices in the original
    DiGraph ``digr`` -- except for the base vertex.
    
    INPUT:

        - ``digr`` -- DiGraph

    OUTPUT: 

        - DiGraph

    EXAMPLE ::
        
        sage: from stallings_graphs.about_words import translate_alphabetic_Word_to_numeric, show_rooted_graph, bouquet, NT_fold
        sage: L1 = ['bABcac','abcBA','baaCB','abABcaCA']
        sage: L2 = [translate_alphabetic_Word_to_numeric(w) for w in L1]
        sage: G = bouquet(L2)
        sage: GG = NT_fold(G)
        sage: show_rooted_graph(GG, base_vertex=0)
        Graphics object consisting of 62 graphics primitives
    
    """
    NT_vertices,NT_edge_structure = NT_data_structures_initialization(digr)
    NT_unfolded = NT_initially_unfolded_construction(digr,NT_vertices,NT_edge_structure)
    while NT_unfolded:
#        print 'NT_unfolded is', NT_unfolded
        u = NT_unfolded.pop()
#        print 'I popped {} from NT_unfolded'.format(u)
        if NT_is_vertex_unfolded(u,NT_vertices,NT_edge_structure):            
            a = 1
            while len(NT_edge_structure[a][u][0]) < 2 and len(NT_edge_structure[a][u][1]) < 2:
                a = a + 1
            if len(NT_edge_structure[a][u][0]) > 1:
                i = 0
            else:
                i = 1
            v1 = NT_edge_structure[a][u][i].pop()
            v2 = NT_edge_structure[a][u][i].pop()
#            print 'it turns out I need to merge {} and {}'.format(v1,v2)
#            print '{} is a root right now?'.format(v1),v1 == NT_vertices.find(v1)
#            print '{} is a root right now?'.format(v2),v2 == NT_vertices.find(v2)
            NT_edge_structure[a][u][i].add(v1)
            NT_edge_structure[a][u][i].add(v2)
            NT_fold_edge(NT_vertices,NT_edge_structure,NT_unfolded,u,v1,v2)
 #       else:
 #           print 'I found a case where a registered unfolded vertex was in fact folded'
    folded_vertices = NT_vertices.root_to_elements_dict().keys()
  #  print 'folded_vertices is', folded_vertices
    folded_edges_temp = set()
    for a in NT_edge_structure.keys():
        for u in folded_vertices:
            for v in NT_edge_structure[a][u][0]:
                #[0] is incoming
                folded_edges_temp.add((NT_vertices.find(v),u,a))
            for v in NT_edge_structure[a][u][1]:
                #[1] is outgoing
                folded_edges_temp.add((u,NT_vertices.find(v),a))
    folded_edges = [x for x in folded_edges_temp]
#
# now make sure that the base vertex is still called 0
    r = NT_vertices.find(0)
    if r != 0:
        for i in range(len(folded_edges)):
            if folded_edges[i][0] == r:
                folded_edges[i] = (0,folded_edges[i][1],folded_edges[i][2])
            if folded_edges[i][1] == r:
                folded_edges[i] = (folded_edges[i][0],0,folded_edges[i][2])
        folded_vertices.remove(r)
        folded_vertices.append(0)
#
# now rename the vertices so that they form an initial segment [0..n]
    GG = DiGraph([folded_vertices,folded_edges], format='vertices_and_edges', loops=True, multiedges=True)
    GGG = normalize_vertex_names(GG)
#
    return GGG

##############################
### Finding a spanning tree, rooted at vertex 0
### along with the words labeling the paths in the
### tree to each vertex
##############################

def spanning_tree_and_paths(G,root=0):
    r"""
    Return a spanning tree `T` of this DiGraph, a list of the leaves of `T`, and shortest paths in `T`, from the root to each vertex.
    
    ``G`` is expected to be a DiGraph with numerical edge labels. Computes a spanning tree `T`
    (also a DiGraph) by breadth first search starting at vertex ``root`` --, along with a list of the non-root
    of `T`, and a dictionary associating with each vertex `v` the word labeling the geodesic path in `T`
    from ``root`` to `v`.
    
    INPUT:

        - ``G`` -- DiGraph
        - ``root`` -- a vertex of ``G``

    OUTPUT: 

        - DiGraph

    EXAMPLES::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_words import spanning_tree_and_paths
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
    to_be_handled = []
    to_be_handled.append(root)
    visited_vertices = set()
    visited_edges = []
    list_of_leaves = []
    path_in_tree = {}
    path_in_tree[root] = Word()
    while to_be_handled:
        v = to_be_handled[0]
        to_be_handled[:1] = []
        visited_vertices.add(v)
        is_leaf = True
        if v == root:
            is_leaf = False
        for w in G.neighbors_out(v):
            if w != v and w not in visited_vertices:
                visited_vertices.add(w)
                to_be_handled.append(w)
                x = G.edge_label(v,w)[0]
                visited_edges.append((v,w,x))
                path_in_tree[w] = path_in_tree[v] + Word([x])
                is_leaf = False
        for w in G.neighbors_in(v):
            if w != v and w not in visited_vertices:
                visited_vertices.add(w)
                to_be_handled.append(w)
                x = G.edge_label(w,v)[0]
                visited_edges.append((w,v,x))
                path_in_tree[w] = path_in_tree[v] + Word([inverse_letter(x)])
                is_leaf = False
        if is_leaf:
            list_of_leaves.append(v)
    return DiGraph(visited_edges,multiedges = True), list_of_leaves, path_in_tree


##############################
### Misc graphs and automata: relabeling, normalize vertex names, pruning,
### product, cyclic reduction
##############################

def relabeling(G, R):
    r"""
    Relabels this DiGraph using the given permutation.
    
    ``G`` is expected to a DiGraph with vertices labeled 0..n-1. ``R`` is expected to be a permutation
    of 0..n-1. (No verification is made of that fact.) The output DiGraph is obtained from ``G`` by
    relabeling the vertices of G using the permutation R. 
            
    INPUT:

        - ``G`` -- DiGraph

    OUTPUT: 

        - DiGraph

    EXAMPLES::
    
        sage: from stallings_graphs.about_words import relabeling
        sage: G = DiGraph([[0,1,2,3,4],[(0,0,1), (0,1,2), (0,4,3), (1,0,2), (1,2,1), (1,2,3), (2,3,2), (2,3,3), (4,3,1)]], format='vertices_and_edges', loops=True, multiedges=True)
        sage: R = [4,1,0,3,2]
        sage: GG = relabeling(G,R)
        sage: GG
        Looped multi-digraph on 5 vertices
                
    """
    
    new_edges = [(R[u],R[v],x) for (u,v,x) in G.edges()]
    return DiGraph([G.vertices(), new_edges], format='vertices_and_edges', loops=True, multiedges=True)

def exchange_labels(G,i,j):
    r"""
    Exchanges the given vertex names in this DiGraph.
    
    ``G`` is expected to be a DiGraph with vertices `0..n-1`, and ``i``, ``j``
    are expected to be vertices of `G`. Produces an isomorphic DiGraph, where the names of the vertices
    `i` and `j` have been exchanged.
    
    INPUT:

        - ``G`` -- DiGraph
        - ``i`` -- integer
        - ``j`` -- integer

    OUTPUT: 

        - DiGraph

    EXAMPLES::
    
        sage: from stallings_graphs.about_words import exchange_labels
        sage: G = DiGraph([[0,1,2,3,4],[(0,0,1), (0,1,2), (0,4,3), (1,0,2), (1,2,1), (1,2,3), (2,3,2), (2,3,3), (4,3,1)]], format='vertices_and_edges', loops=True, multiedges=True)
        sage: G = exchange_labels(G,0,3)
        sage: G
        Looped multi-digraph on 5 vertices
        
    """
    if i == j:
        return G
    u = min(i,j)
    v = max(i,j)
    R = range(u) + [v] + range(u + 1,v) + [u] + range(v + 1,len(G.vertices()))
    return relabeling(G,R)
    

def normalize_vertex_names(G):
    r"""
    Rename the vertices of this DiGraph so they are of the form `[0..n-1]`.
    
    ``G`` is expected to be a DiGraph with vertex set a set of integers (or at least
    sortable elements). The output DiGraph is isomorphic to `G`, with vertices labeled
    `0..n-1`, where the new vertex names respect the original order on vertex identifiers.
            
    INPUT:

        - ``G`` -- DiGraph

    OUTPUT: 

        - DiGraph

    EXAMPLES::
    
        sage: from stallings_graphs.about_words import normalize_vertex_names
        sage: G = DiGraph([[1,3,7,10,11],[(1,1,1), (1,3,2), (1,11,3), (3,1,2), (3,7,1), (3,7,3), (7,10,2), (7,10,3), (11,10,1)]], format='vertices_and_edges', loops=True, multiedges=True)
        sage: GG = normalize_vertex_names(G)
        sage: GG.vertices()
        [0, 1, 2, 3, 4]
        
    """
    V = G.vertices()
    V.sort()
    D = dict()
    for i,p in enumerate(V):
        D[p] = i
    newedgelist = [(D[p],D[q],i) for (p,q,i) in G.edges()]
    return DiGraph([range(len(V)),newedgelist], format='vertices_and_edges', loops=True, multiedges=True)


def pruning(G):
    r"""
    Prune a DiGraph, by iteratively removing degree 1 vertices other than the base vertex (vertex 0).
    
    ``G`` is expected to be DiGraph G with numerical edge labels, with vertex set of
    the form `[0..n]`. The output is another DiGraph, obtained from `G` by iteratively
    removing the degree 1 vertices other than vertex 0 -- and relabeling the vertices other than 0
    so that the vertex set is of the form `[0..m]`.
    
    INPUT:

        - ``G`` -- DiGraph

    OUTPUT: 

        - DiGraph

    EXAMPLES ::
    
        sage: from stallings_graphs.about_words import bouquet, NT_fold, pruning
        sage: L = [[2,1,-2,2,1,-2], [2,3,1,-3,3,1,-2]]
        sage: G = bouquet(L)
        sage: GG = NT_fold(G)
        sage: GG
        Looped multi-digraph on 5 vertices
        
        ::
        
        sage: GGG = pruning(GG)
        sage: GGG
        Looped multi-digraph on 3 vertices
    
    """
    T,list_of_leaves,D = spanning_tree_and_paths(G, root = 0)
    if len(G.vertices()) > 1:
        while list_of_leaves:
            v = list_of_leaves.pop()
            if len(G.neighbors_in(v)) + len(G.neighbors_out(v)) == 1:
                w = T.neighbors(v)[0]
                G.delete_vertex(v)
                T.delete_vertex(v)
                if w != 0 and len(G.neighbors_in(w)) + len(G.neighbors_out(w)) == 1:
                    list_of_leaves.append(w)
    GG = normalize_vertex_names(G)
    return GG
        
def fibered_product(G1,G2):
    r"""
    Compute the fibered product (aka direct product) of two edge-labeled graphs.
    
    ``G1`` and ``G2`` are assumed to be DiGraphs, with edges labeled by positive integers.
    Their fibered product is the DiGraph whose vertex set is the Cartesian product
    `G1.vertices() \times G2.vertices()` and whose edges are as follows:
    there is an `i`-labeled edge from `(u1,u2)` to `(v1,v2)` if and only if `G1` has an
    `i`-labeled edge from `u1` to `v1` and `G2` has an `i`-labeled edge from `u2` to `v2`.
    
    INPUT:

        - ``G1`` -- DiGraph
        - ``G2`` -- DiGraph

    OUTPUT: 

        - DiGraph

    EXAMPLES ::
        sage: from stallings_graphs.about_words import fibered_product
        sage: V1 = range(3)
        sage: E1 = [(i,j,abs(i-j)) for i in V1 for j in V1]
        sage: G1 = DiGraph([V1,E1], format='vertices_and_edges', loops=True, multiedges=True)
        sage: V2 = range(3)
        sage: E2 = [(i,j,abs(i-j+1)) for i in V2 for j in V2]
        sage: G2 = DiGraph([V2,E2], format='vertices_and_edges', loops=True, multiedges=True)
        sage: G12 = fibered_product(G1,G2)
        sage: G12.vertices()
        [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)]
        
        ::
        
        sage: len(G12.edges())
        26
    
    """
    if G1.edges():
        r1 = max(G1.edge_labels())
    else:
        r1 = 0
    if G2.edges():
        r2 = max(G2.edge_labels())
    else:
        r2 = 0
    vertices = [(u1,u2) for u1 in G1.vertices() for u2 in G2.vertices()]
    edges = []
    for (u1,v1,i) in G1.edges():
        for  (u2,v2,j) in G2.edges():
            if i == j:
                edges.append(((u1,u2),(v1,v2),i))
    return DiGraph([vertices,edges], format='vertices_and_edges', loops=True, multiedges=True)


def cyclic_reduction(G,trace=False):
    r"""
    Return the cyclic reduction of the DiGraph G.
    
    ``G`` is expected to be DiGraph with numerical edge labels and vertex set of the form `[0..n]`.
    The cyclic reduction is obtained by iteratively deleting vertices of degree 1 (including the
    base vertex -- that is the difference with the ``pruning`` method). Its vertex set is
    normalized to be of the form `[0..m]`. Note that the vertex labeled `0` in the cyclic
    reduction need not be the same as in the ``G`` (but it will be the same if the base vertex
    of `G` belongs to the cyclic reduction). If ``trace`` is set to ``True``, the output includes,
    in addition to the cyclic reduction of ``G``, the Word which labels the 
    shortest path from vertex 0 to a vertex that is preserved in the algorithm. 
    
    INPUT:
    
    - ``G``-- digraph; the vertex set is assumed to be 0..n and the edge labels are
      numerical.
    - ``trace``-- boolean
      
    OUTPUT: if ``trace`` is set to ``False``:
    
    - a Digraph
    
    else:
    
    - a pair `(GG, w)` of a DiGraph and a Word.
    
    EXAMPLES::
    
        sage: from stallings_graphs import FinitelyGeneratedSubgroup
        sage: from stallings_graphs.about_words import cyclic_reduction, pruning, normalize_vertex_names
        sage: L = ['ababA', 'aBabbabA', 'aababABAA']
        sage: H = FinitelyGeneratedSubgroup.from_generators(L, alphabet_type='abc')
        sage: G = H.stallings_graph()
        sage: G
        Looped multi-digraph on 6 vertices
        
        ::
        
        sage: G2 = cyclic_reduction(G)
        sage: G2
        Looped multi-digraph on 5 vertices
        
        ::
        
        sage: G2,w = cyclic_reduction(G,trace=True)
        sage: w
        word: 1
        
    """
    if len(G.vertices()) > 1:
        GG = pruning(G)
        extremity = 0
        w = Word()
        while len(GG.neighbors_in(extremity)) + len(GG.neighbors_out(extremity)) == 1:
            vv = GG.neighbors(extremity)[0]
            if vv in GG.neighbors_in(extremity):
                a = GG.edge_label(vv,extremity)
                ww = group_inverse(Word(a))
            else:
                a = GG.edge_label(extremity,vv)
                ww = Word(a)
            GG.delete_vertex(extremity)
            extremity = vv
            w = w + ww
    GGG = normalize_vertex_names(GG)
    return (GGG,w) if trace else GGG






