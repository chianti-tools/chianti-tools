"""Deprecated compatibility wrapper for :mod:`chianti_tools.rc_mc`.

The reusable recombination-line Monte Carlo helpers were renamed from
``orl_mc`` to ``rc_mc`` in v0.2.39 because they apply to recombination lines in
general, not only optical recombination lines.
"""

from .rc_mc import *  # noqa: F401,F403
