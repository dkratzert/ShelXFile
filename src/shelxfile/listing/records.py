"""
The data records found in a SHELXL listing (.lst) file.

Atom names are written as in the listing, without the ``^a`` disorder marker:
``O1``, ``O1_4`` (residue 4) or ``O1_$2`` (symmetry equivalent, see
:attr:`~shelxfile.listing.listfile.ListFile.symmetry_operations`).
An ``esd`` is ``None`` if SHELXL did not give one. Any number which did not fit
its column, and was therefore printed as stars, is ``nan``.

In bond tables, SHELXL has only nine characters for an atom name after the
seventh neighbour. ``may_be_truncated`` marks names which used all of them.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class RValues:
    """Figures of merit of the final structure factor calculation."""
    r1_gt: float | None = None
    r1_all: float | None = None
    wr2: float | None = None
    goof: float | None = None
    restrained_goof: float | None = None
    data: int | None = None
    #: Number of reflections with Fo > 4sig(Fo), the basis of ``r1_gt``.
    data_gt: int | None = None
    parameters: int | None = None
    restraints: int | None = None


@dataclass(frozen=True)
class Bond:
    atom1: str
    atom2: str
    distance: float
    esd: float | None = None
    #: ``atom2`` may be cut off.
    may_be_truncated: bool = False


@dataclass(frozen=True)
class Angle:
    """The angle atom1-atom2-atom3 in degrees, with atom2 at the vertex."""
    atom1: str
    atom2: str
    atom3: str
    value: float
    esd: float | None = None
    #: ``atom1`` may be cut off.
    may_be_truncated: bool = False


@dataclass(frozen=True)
class Torsion:
    atoms: tuple[str, str, str, str]
    value: float
    esd: float | None = None


@dataclass(frozen=True)
class PlaneAtom:
    name: str
    #: Distance from the plane in Angstroms.
    deviation: float
    esd: float | None
    #: False for atoms that were not used to define the plane.
    fitted: bool


@dataclass(frozen=True)
class Plane:
    """A least-squares plane ``a x + b y + c z = d`` from ``MPLA``."""
    coefficients: tuple[float, float, float]
    coefficient_esds: tuple[float | None, float | None, float | None]
    d: float
    d_esd: float | None
    atoms: tuple[PlaneAtom, ...]
    rmsd: float
    angle_to_previous: float | None = None
    angle_esd: float | None = None


@dataclass(frozen=True)
class HydrogenBond:
    """A hydrogen bond requested with ``HTAB D A``."""
    donor: str
    hydrogen: str
    acceptor: str
    dh: float
    ha: float
    da: float
    angle: float
    dh_esd: float | None = None
    ha_esd: float | None = None
    da_esd: float | None = None
    angle_esd: float | None = None


@dataclass(frozen=True)
class HydrogenBondCandidate:
    """A possible hydrogen bond found by a ``HTAB`` without atoms."""
    donor: str
    hydrogen: str
    acceptor: str
    dh: float
    ha: float
    da: float
    angle: float
    #: Operator applied to the acceptor, e.g. ``-x, -y, -z``.
    symmetry_operation: str | None = None
