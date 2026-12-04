from .pyngcore import *


def _unpickle(cls, state):
    """reconstructor for objects that pickle through __reduce__ (see python_ngcore.hpp)"""
    return cls.__ngs_unpickle__(state)
