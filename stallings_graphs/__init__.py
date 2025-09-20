# print(45)
#
# For Sphinx to work, we first need to import the Sage library
try:
    from sage.all_cmdline import *
except ImportError:
    import sage.all__sagemath_modules

from stallings_graphs.partial_injections import PartialInjection
from stallings_graphs.finitely_generated_subgroup import FinitelyGeneratedSubgroup
from stallings_graphs.finitely_generated_subgroup_of_modular import FGSubgroup_of_modular
