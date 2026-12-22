"""
Parsers for the individual sections of a SHELXL listing (.lst) file.

Every function takes the unmodified lines of the whole listing and returns the
records of one section. A missing section gives an empty result.
"""

from __future__ import annotations

import re
from dataclasses import replace

from shelxfile.listing.records import (
    Angle,
    Bond,
    HydrogenBond,
    HydrogenBondCandidate,
    Plane,
    PlaneAtom,
    RValues,
    Torsion,
)


# SHELXL writes fixed-format columns: neighbouring values can touch without a
# space, and a value which does not fit its column is printed as stars. The
# patterns therefore rely on the number of decimals instead of on spaces.
def _number(decimals: int) -> str:
    return rf'(?:-?\d+\.\d{{{decimals}}}|\*+)'


_D2, _D3, _D4 = _number(2), _number(3), _number(4)

#: SHELXL appends e.g. ``^a`` to the names of disordered atoms.
_DISORDER_MARKER = re.compile(r'\^[a-z]*')

_OPERATORS_HEADER = re.compile(r'^ Operators for generating equivalent atoms:')
_OPERATOR = re.compile(r'^ (\$\d+)\s*(.+?)\s*$')

_BOND_TABLE_HEADER = re.compile(r'^ (\S+?)\s*-\s+Distance\s+Angles\s*$')
#: Columns of a bond table row: a space, the atom name, then the values.
_ROW_NAME = slice(1, 10)
_ROW_VALUES = 10
#: Columns of the footer naming the table's atom and its first seven neighbours.
_FOOTER_FIRST_NEIGHBOUR = 33
_FOOTER_WIDTH = 14
_FOOTER_NEIGHBOURS = 7
_DISTANCE = re.compile(rf'\s*({_D4})(?:\s*\(\s*({_D4})\s*\))?')
_ANGLE = re.compile(rf'\s*({_D2})(?:\s*\(\s*({_D2})\s*\))?')

_TORSION = re.compile(rf'^\s*({_D2})(?:\s*\(\s*({_D2})\s*\))?\s*(\S+) - (\S+) - (\S+) - (\S+)\s*$')

_TERM = rf'({_D4})(?:\s*\(\s*({_D4})\s*\))?'
_PLANE_EQUATION = re.compile(rf'^\s*{_TERM}\s*x\s*([+-])\s*{_TERM}\s*y\s*([+-])\s*{_TERM}\s*z\s*=\s*{_TERM}\s*$')
_PLANE_ANGLE = re.compile(rf'Angle to previous plane.*=\s*({_D3})(?:\s*\(\s*({_D3})\s*\))?')
_PLANE_ATOM = re.compile(rf'^ ([* ])\s*({_D4})(?:\s*\(\s*({_D4})\s*\))?\s*([A-Za-z]\S*)\s*$')
_PLANE_RMSD = re.compile(rf'Rms deviation of fitted atoms\s*=\s*({_D4})')

# The esd of the last digits follows in parentheses: 3.642(2)
_COMPACT = r'(-?\d+(?:\.\d+)?|\*+)(?:\((\d+|\*+)\))?'
_HYDROGEN_BOND = re.compile(rf'^\s*{_COMPACT}\s+{_COMPACT}\s+{_COMPACT}\s+{_COMPACT}\s*'
                            r'([A-Za-z][^\s-]*)-([^\s.]+)\.\.\.(\S+)\s*$')
_CANDIDATE = re.compile(rf'^ ([A-Za-z][^\s-]*)-(\S+?)\s*(\d\.\d{{3}}|\*+)\s*({_D3})\s*({_D2})\s*({_D3})'
                        r'\s*([A-Za-z]\S*)(?:\s*\[\s*(.*?)\s*\])?\s*$')

_DATA_AND_PARAMETERS = re.compile(r'before cycle\s*\d+\s*for\s*(\d+)\s*data and\s*\d+\s*/\s*(\d+)\s*parameters')
_RESTRAINED_GOOF = re.compile(rf'Restrained GooF =\s*{_D3}\s*for\s*(\d+)\s*restraints')
_ALL_DATA = re.compile(rf'^ wR2 =\s*({_D4}), GooF = S =\s*({_D3}), Restrained GooF =\s*({_D3})\s*for all data')
_R1 = re.compile(rf'^ R1 =\s*({_D4})\s*for\s*(\d+)\s*Fo > 4sig\(Fo\) and\s*({_D4})\s*for all\s*(\d+)\s*data')


def parse_symmetry_operations(lines: list[str]) -> dict[str, str]:
    operations = {}
    for header, header_line in enumerate(lines):
        if not _OPERATORS_HEADER.match(header_line):
            continue
        for line in lines[header + 1:]:
            match = _OPERATOR.match(line)
            if not match:
                break
            operations[match[1]] = match[2]
    return operations


def parse_bonds_and_angles(lines: list[str]) -> tuple[list[Bond], list[Angle]]:
    """Reads the "Bond lengths and angles" tables.

    Each table lists the neighbours of one atom, followed by the angles to the
    preceding neighbours (SHELXL prints at most seven per row). A bond appears
    in the tables of both of its atoms but is returned only once.
    """
    bonds: list[Bond] = []
    angles: list[Angle] = []
    listed: set[tuple[str, str]] = set()
    for number, line in enumerate(lines):
        if not (header := _BOND_TABLE_HEADER.match(line)):
            continue
        center = _clean_name(header[1])
        rows, footer = _split_bond_table(lines[number + 1:])
        neighbours = _neighbour_names([row for row, _ in rows], footer)
        for index, ((row, distance), (name, truncated)) in enumerate(zip(rows, neighbours)):
            if (name, center) not in listed:
                bonds.append(Bond(center, name, _float(distance[1]), _optional_float(distance[2]),
                                  may_be_truncated=truncated))
            listed.add((center, name))
            values = _ANGLE.findall(row, distance.end())
            angles.extend(Angle(name, center, other, _float(value), _optional_float(esd),
                                may_be_truncated=truncated)
                          for (other, _), (value, esd) in zip(neighbours[:index], values))
    return bonds, angles


def _split_bond_table(lines: list[str]) -> tuple[list[tuple[str, re.Match[str]]], str]:
    """Returns the rows of a bond table, each with its matched distance, and the footer line."""
    rows: list[tuple[str, re.Match[str]]] = []
    for line in lines:
        distance = _DISTANCE.match(line, _ROW_VALUES)
        if not (line[1:2].strip() and distance):
            return rows, line
        rows.append((line, distance))
    return rows, ''


def _neighbour_names(rows: list[str], footer: str) -> list[tuple[str, bool]]:
    """The neighbour of each row and whether its name may be cut off.

    Rows have room for nine characters only, so the first seven names are taken
    from the footer, which has them in full.
    """
    names = []
    for index, row in enumerate(rows):
        start = _FOOTER_FIRST_NEIGHBOUR + index * _FOOTER_WIDTH
        full_name = footer[start:start + _FOOTER_WIDTH].strip() if index < _FOOTER_NEIGHBOURS else ''
        if full_name:
            names.append((_clean_name(full_name), False))
        else:
            field = row[_ROW_NAME].strip()
            names.append((_clean_name(field), len(field) == _ROW_NAME.stop - _ROW_NAME.start))
    return names


def parse_torsions(lines: list[str]) -> list[Torsion]:
    return [Torsion(atoms=(_clean_name(match[3]), _clean_name(match[4]),
                           _clean_name(match[5]), _clean_name(match[6])),
                    value=_float(match[1]), esd=_optional_float(match[2]))
            for match in map(_TORSION.match, lines) if match]


def parse_planes(lines: list[str]) -> list[Plane]:
    return [_parse_plane(equation, lines[number + 1:])
            for number, line in enumerate(lines)
            if (equation := _PLANE_EQUATION.match(line))]


def _parse_plane(equation: re.Match[str], following_lines: list[str]) -> Plane:
    a, a_esd, b_sign, b, b_esd, c_sign, c, c_esd, d, d_esd = equation.groups()
    atoms: list[PlaneAtom] = []
    angle = angle_esd = None
    rmsd = 0.0
    for line in following_lines:
        if match := _PLANE_RMSD.search(line):
            rmsd = _float(match[1])
            break
        if match := _PLANE_ANGLE.search(line):
            angle, angle_esd = _float(match[1]), _optional_float(match[2])
        elif match := _PLANE_ATOM.match(line):
            atoms.append(PlaneAtom(name=_clean_name(match[4]), deviation=_float(match[2]),
                                   esd=_optional_float(match[3]), fitted=match[1] == '*'))
    return Plane(coefficients=(_float(a), _signed(b_sign, b), _signed(c_sign, c)),
                 coefficient_esds=(_optional_float(a_esd), _optional_float(b_esd), _optional_float(c_esd)),
                 d=_float(d), d_esd=_optional_float(d_esd), atoms=tuple(atoms), rmsd=rmsd,
                 angle_to_previous=angle, angle_esd=angle_esd)


def parse_hydrogen_bonds(lines: list[str]) -> list[HydrogenBond]:
    bonds = []
    for match in map(_HYDROGEN_BOND.match, lines):
        if not match:
            continue
        (dh, dh_esd), (ha, ha_esd), (da, da_esd), (angle, angle_esd) = (
            _value_and_esd(match[group], match[group + 1]) for group in (1, 3, 5, 7))
        bonds.append(HydrogenBond(donor=_clean_name(match[9]), hydrogen=_clean_name(match[10]),
                                  acceptor=_clean_name(match[11]),
                                  dh=dh, ha=ha, da=da, angle=angle,
                                  dh_esd=dh_esd, ha_esd=ha_esd, da_esd=da_esd, angle_esd=angle_esd))
    return bonds


def parse_hydrogen_bond_candidates(lines: list[str]) -> list[HydrogenBondCandidate]:
    return [HydrogenBondCandidate(donor=_clean_name(match[1]), hydrogen=_clean_name(match[2]),
                                  acceptor=_clean_name(match[7]),
                                  dh=_float(match[3]), ha=_float(match[4]), angle=_float(match[5]),
                                  da=_float(match[6]), symmetry_operation=match[8])
            for match in map(_CANDIDATE.match, lines) if match]


def parse_r_values(lines: list[str]) -> RValues:
    """Reads the figures of merit following the final structure factor calculation."""
    start = next((number for number, line in enumerate(lines)
                  if 'Final Structure Factor Calculation' in line), None)
    if start is None:
        return RValues()
    values = RValues()
    for line in lines[start:]:
        if match := _DATA_AND_PARAMETERS.search(line):
            values = replace(values, data=int(match[1]), parameters=int(match[2]))
        elif match := _RESTRAINED_GOOF.search(line):
            values = replace(values, restraints=int(match[1]))
        elif match := _ALL_DATA.match(line):
            values = replace(values, wr2=_float(match[1]), goof=_float(match[2]),
                             restrained_goof=_float(match[3]))
        elif match := _R1.match(line):
            return replace(values, r1_gt=_float(match[1]), data_gt=int(match[2]), r1_all=_float(match[3]))
    return values


def _clean_name(name: str) -> str:
    return _DISORDER_MARKER.sub('', name)


def _float(text: str) -> float:
    """A number from the listing, ``nan`` if SHELXL could only print stars."""
    return float('nan') if text.startswith('*') else float(text)


def _optional_float(text: str | None) -> float | None:
    return _float(text) if text else None


def _signed(sign: str, number: str) -> float:
    return -_float(number) if sign == '-' else _float(number)


def _value_and_esd(value: str, esd_digits: str | None) -> tuple[float, float | None]:
    if esd_digits is None:
        return _float(value), None
    if esd_digits.startswith('*') or value.startswith('*'):
        return _float(value), float('nan')
    decimals = len(value.partition('.')[2])
    return float(value), round(int(esd_digits) / 10 ** decimals, decimals)
