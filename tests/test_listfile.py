"""Reading results from SHELXL listing (.lst) files.

``listing_2240189.lst`` is SHELXL-2018/3 output for ``2240189.res`` with
``L.S. 4``, ``ACTA``, ``BOND $H``, ``CONF``, ``CONN 16 3.3 Fe1`` and two
``MPLA`` instructions added.
"""

from __future__ import annotations

import math
import shutil
from pathlib import Path

import pytest

from shelxfile import ListFile, Shelxfile
from shelxfile.listing import Angle, Bond

LISTING = Path(__file__).parent / 'resources' / 'listing_2240189.lst'


@pytest.fixture(scope='module')
def lst() -> ListFile:
    return ListFile(LISTING)


def test_r_values(lst: ListFile) -> None:
    r = lst.r_values
    assert (r.r1_gt, r.r1_all, r.wr2, r.goof) == (0.0413, 0.0423, 0.0916, 1.113)
    assert (r.data, r.data_gt, r.parameters, r.restraints) == (658, 640, 60, 0)


def test_symmetry_operations(lst: ListFile) -> None:
    assert lst.symmetry_operations['$1'] == '-x+2/3, -x+y+1/3, -z+5/6'


def test_bonds_and_angles(lst: ListFile) -> None:
    assert Bond('Fe1', 'O1_$11', 2.0074, 0.002) in lst.bonds
    assert Angle('H1B', 'O1', 'H1A', 112.03, 4.26) in lst.angles
    # Listed by both atoms, returned once:
    assert [b for b in lst.bonds if {b.atom1, b.atom2} == {'Fe1', 'O1'}] == [Bond('Fe1', 'O1', 2.0074, 0.002)]


def test_names_beyond_the_seventh_neighbour_are_flagged_if_they_fill_the_column(lst: ListFile) -> None:
    truncated = {b.atom2 for b in lst.bonds if b.may_be_truncated}
    # O3'_$13 is just as long, but the seventh neighbour is named in full.
    assert truncated == {"O3'_$12", "O3'_$11", "O3'_$10"}


def test_torsions(lst: ListFile) -> None:
    assert lst.torsions[0].atoms == ('O2_$1', 'Cl1', 'O2', 'Fe1_$7')
    assert (lst.torsions[0].value, lst.torsions[0].esd) == (169.61, 0.29)


def test_planes(lst: ListFile) -> None:
    first, second = lst.planes
    assert first.coefficients == (4.6946, -2.5560, 10.7580)
    assert (first.d, first.rmsd, first.angle_to_previous) == (4.9001, 0.4515, None)
    assert [a.name for a in first.atoms] == ['O1', 'O2', 'O3', 'O4', 'Cl1', 'Fe1']
    assert (second.angle_to_previous, second.angle_esd) == (23.832, 0.264)


def test_specified_hydrogen_bonds(lst: ListFile) -> None:
    bond = lst.hydrogen_bonds[2]
    assert (bond.donor, bond.hydrogen, bond.acceptor) == ('O1', 'H1A', "O2'_$1")
    assert (bond.da, bond.da_esd, bond.angle, bond.angle_esd) == (3.153, 0.014, 170, 4)


def test_hydrogen_bond_candidates(lst: ListFile) -> None:
    candidate = lst.hydrogen_bond_candidates[1]
    assert (candidate.acceptor, candidate.da) == ('O2', 2.744)
    assert candidate.symmetry_operation == '-x+2/3, -x+y+1/3, -z+5/6'
    assert lst.hydrogen_bond_candidates[0].symmetry_operation is None


def _list_file(tmp_path: Path, text: str) -> ListFile:
    path = tmp_path / 'test.lst'
    path.write_text(text)
    return ListFile(path)


def test_missing_sections_are_empty(tmp_path: Path) -> None:
    empty = _list_file(tmp_path, 'nothing to see\n')
    assert empty.r_values.r1_gt is None
    assert not (empty.bonds or empty.angles or empty.torsions or empty.planes or empty.hydrogen_bonds)


def test_touching_columns(tmp_path: Path) -> None:
    lst = _list_file(tmp_path, ' O1_9999 -       Distance        Angles\n'
                               ' Fe1_9999  2.0074 (0.0020) \n'
                               ' H999_999975.0784 (9.9990)  109.95 (9.99)\n'
                               '                 O1_9999         Fe1_9999      H999_9999     \n'
                               '\n'
                               '  -175.52(104.13)  C1 - C2 - C3 - C4\n'
                               ' O1-H1A_1234570.829    2.863157.14    3.642    Cl1^a\n')
    assert (lst.bonds[1].atom2, lst.bonds[1].distance) == ('H999_9999', 75.0784)
    assert lst.angles[0].value == 109.95
    assert (lst.torsions[0].value, lst.torsions[0].esd) == (-175.52, 104.13)
    candidate = lst.hydrogen_bond_candidates[0]
    assert (candidate.hydrogen, candidate.dh, candidate.angle) == ('H1A_123457', 0.829, 157.14)


def test_stars_are_nan(tmp_path: Path) -> None:
    lst = _list_file(tmp_path, ' C1 -            Distance        Angles\n'
                               ' C2        1.5000 (******) \n'
                               '\n'
                               '  ****** ( 4.90)  C1 - C2 - C3 - C4\n'
                               '  0.83(**)      2.86(5)      ********     157(4)       O1-H1A...Cl1\n')
    assert math.isnan(lst.bonds[0].esd)
    assert math.isnan(lst.torsions[0].value)
    assert math.isnan(lst.hydrogen_bonds[0].dh_esd)
    assert math.isnan(lst.hydrogen_bonds[0].da)


def test_shelxfile_listing_is_loaded_lazily(tmp_path: Path) -> None:
    resfile = tmp_path / 'test.res'
    shutil.copy(LISTING.with_name('2240189.res'), resfile)
    shx = Shelxfile()
    shx.read_file(resfile)
    assert shx.listing is None
    # The listing appears after the res file was read:
    shutil.copy(LISTING, tmp_path / 'test.lst')
    listing = shx.listing
    assert listing.r_values.r1_gt == 0.0413
    assert shx.listing is listing
    shx.reload()
    assert shx.listing is not listing
