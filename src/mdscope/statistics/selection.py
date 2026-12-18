"""The section 5 interaction occupancy screen: an exact, unrounded inclusive union over systems."""

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from typing import Literal

SCREEN_THRESHOLD = 0.20


@dataclass(frozen=True)
class ScreenState:
    """Whether a pair identity's bounded inference runs, and why.

    ``qualified``: at least one compared system reaches the threshold, so every
    supported side, measured zeros included, keeps inference. ``screened``:
    every system with a population is resolved and below it. ``unresolved``:
    none qualifies but some system's occupancy is unavailable, so a
    below-threshold claim is not confirmed. ``unavailable``: no compared system
    has the population. Screening never changes point estimates.
    """

    status: Literal["qualified", "screened", "unresolved", "unavailable"]
    qualifying: tuple
    unresolved: tuple


def occupancy_union(occupancy: Mapping, *, threshold: float = SCREEN_THRESHOLD) -> ScreenState:
    """Screen one identity on the unrounded system occupancies of all compared systems.

    ``occupancy`` maps each compared system with the population to its
    equal-replica occupancy, or to ``None`` when complete support is
    unresolved. Systems without the population are left out. Values are
    compared exactly: pass ``Fraction`` occupancies from integer counts; a
    float is taken at its exact binary value. ``threshold`` is read as the
    decimal it is written as, so 0.20 is exactly 1/5 and is inclusive.
    """
    bound = Fraction(str(threshold))
    if not 0 <= bound <= 1:
        raise ValueError("The occupancy threshold is a fraction in [0, 1]")
    qualifying, unresolved = [], []
    for system, value in sorted(occupancy.items()):
        if value is None:
            unresolved.append(system)
        elif not 0 <= Fraction(value) <= 1:
            raise ValueError(f"Occupancy of {system} is not a fraction")
        elif Fraction(value) >= bound:
            qualifying.append(system)
    status = ("qualified" if qualifying else "unresolved" if unresolved
              else "screened" if occupancy else "unavailable")
    return ScreenState(status, tuple(qualifying), tuple(unresolved))
