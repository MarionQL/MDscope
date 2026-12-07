"""The borrowed per-frame coordinate view handed to frame observers."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from numpy.typing import NDArray


@dataclass(frozen=True, eq=False)
class FrameView:
    """One sampled frame in one coordinate phase, valid only during ``update``.

    ``positions`` is ``[atom, 3]`` in Å, in topology atom order, and read-only.
    It borrows the trajectory reader's buffer (source phase) or a per-frame
    fitted copy, so an observer must copy or reduce what it needs before
    ``update`` returns. ``box`` is the read-only ``[3, 3]`` triclinic cell in
    Å, or ``None`` when the frame has no usable cell; fitted views never carry
    a cell, because a rigid fit does not preserve the periodic lattice.

    ``ordinal`` is the replica-local sample index on the frame grid;
    ``source_index`` is the trajectory frame it was decoded from. ``valid`` is
    false when the decoded coordinates are not finite: the observer must then
    record that row as a missing observation rather than a value.
    """

    ordinal: int
    source_index: int
    time_ps: float
    positions: NDArray
    box: NDArray | None
    coordinate_role: Literal["source", "fitted", "validated_msd_source"]
    valid: bool
