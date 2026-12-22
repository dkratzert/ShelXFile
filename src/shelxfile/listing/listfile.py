"""Read-only access to the results in a SHELXL listing (.lst) file."""

from __future__ import annotations

from functools import cached_property
from pathlib import Path

from shelxfile.listing import parsers
from shelxfile.listing.records import (
    Angle,
    Bond,
    HydrogenBond,
    HydrogenBondCandidate,
    Plane,
    RValues,
    Torsion,
)


class ListFile:
    """A SHELXL listing file.

    Each section is parsed when it is first accessed. Sections which are not
    present in the listing are empty.

    >>> lst = ListFile('p21c.lst')  # doctest: +SKIP
    >>> lst.r_values.r1_gt          # doctest: +SKIP
    """

    def __init__(self, path: Path | str) -> None:
        self.path = Path(path)
        self._lines = self.path.read_text(encoding='latin-1').splitlines()

    def __repr__(self) -> str:
        return f"ListFile('{self.path}')"

    @cached_property
    def r_values(self) -> RValues:
        return parsers.parse_r_values(self._lines)

    @cached_property
    def symmetry_operations(self) -> dict[str, str]:
        """Operators behind the ``_$n`` suffixes, e.g. ``{'$1': '-x, -y, -z'}``.

        Empty for a refinement with ``MORE 0``, which does not list them.
        """
        return parsers.parse_symmetry_operations(self._lines)

    @property
    def bonds(self) -> list[Bond]:
        return self._bonds_and_angles[0]

    @property
    def angles(self) -> list[Angle]:
        return self._bonds_and_angles[1]

    @cached_property
    def torsions(self) -> list[Torsion]:
        return parsers.parse_torsions(self._lines)

    @cached_property
    def planes(self) -> list[Plane]:
        return parsers.parse_planes(self._lines)

    @cached_property
    def hydrogen_bonds(self) -> list[HydrogenBond]:
        return parsers.parse_hydrogen_bonds(self._lines)

    @cached_property
    def hydrogen_bond_candidates(self) -> list[HydrogenBondCandidate]:
        return parsers.parse_hydrogen_bond_candidates(self._lines)

    @cached_property
    def _bonds_and_angles(self) -> tuple[list[Bond], list[Angle]]:
        return parsers.parse_bonds_and_angles(self._lines)
