"""Base class of the parameter generators of the filament networks.

Defines :class:`FlmsParamGen`, the type of the generator that the
filament factories return. The draws of the actin worm-like-chain
model are in
:class:`~polnet.sample.filaments.actin.params.HxParamGenBranched`.
"""


class FlmsParamGen:
    """Parameter generator of a filament network; it draws nothing.

    The microtubule build needs no generator and returns an instance
    of this class. The actin build returns its subclass
    :class:`~polnet.sample.filaments.actin.params.HxParamGenBranched`.
    """
