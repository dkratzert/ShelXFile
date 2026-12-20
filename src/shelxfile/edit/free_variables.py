"""Field positions for free-variable references in SHELXL input."""

from __future__ import annotations

import math
import re
from typing import TYPE_CHECKING, NamedTuple

from shelxfile.misc.misc import split_fvar_and_parameter
from shelxfile.shelx.cards import BASF, SWAT

if TYPE_CHECKING:
    from collections.abc import Iterator

    from shelxfile.edit.document import ShelxDocument

_TOKEN = re.compile(r'\S+')
_EXTI = re.compile(r'^EXTI(?:\s|$)', re.IGNORECASE | re.MULTILINE)
_END_INPUT = re.compile(r'^(?:HKLF|END)(?:\s|$)', re.IGNORECASE | re.MULTILINE)

# Positions include the keyword, or the atom name, at index zero.
_ENCODED_FIELDS = {
    'AFIX': (3, 4),     # sof, U
    'HFIX': (2,),      # U
    'PART': (2,),      # sof
    'DFIX': (1,),      # d, not sigma
    'DANG': (1,),      # d
    'CHIV': (1,),      # V
    'BEDE': (4, 5, 6), # a, b1, b2
    'LONE': (3, 4, 5), # a, b1, b2
}


class FreeVariableReference(NamedTuple):
    number: int
    code: float | None = None
    factor: float = 1.0


def data_tokens(line: str) -> Iterator[re.Match[str]]:
    """Yield tokens with physical column spans, excluding comments and the trailing ``=``."""
    return _TOKEN.finditer(line.partition('!')[0].rstrip().removesuffix('='))


def free_variable_reference(keyword: str | None, position: int, token: str) -> FreeVariableReference | None:
    """Identify a reference at a logical token position (``None`` denotes an atom record)."""
    if keyword is None:
        encoded = 2 <= position <= 11  # x, y, z, sof, and up to six U values
    else:
        encoded = position in _ENCODED_FIELDS.get(keyword, ())
    if encoded:
        # DFIX uses a negative sign for antibumping; DANG ignores it. Neither takes a complement.
        return _encoded_reference(token, ignore_sign=keyword in ('DFIX', 'DANG'))
    # SHELXL rounds ABIN indices but truncates the index in each SUMP pair.
    if keyword == 'ABIN' and position in (1, 2):
        return _index_reference(token, round_half_up=True)
    if keyword == 'SUMP' and position >= 4 and position % 2 == 0:
        return _index_reference(token, round_half_up=False)
    return None


def _encoded_reference(token: str, ignore_sign: bool) -> FreeVariableReference | None:
    value = _finite_float(token)
    if value is None:
        return None
    number, factor = split_fvar_and_parameter(abs(value) if ignore_sign else value)
    if abs(number) < 2:
        return None
    return FreeVariableReference(number, value, factor if number > 0 else -factor)


def _index_reference(token: str, round_half_up: bool) -> FreeVariableReference | None:
    value = _finite_float(token)
    if value is None:
        return None
    number = int(value + 0.5) if round_half_up else int(value)
    return FreeVariableReference(number) if number >= 2 else None


def _finite_float(token: str) -> float | None:
    try:
        value = float(token)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def sump_parameter_name(number: int, document: ShelxDocument) -> str | None:
    """Name a SUMP parameter beyond the FVAR list, in SHELXL's refinement order."""
    offset = number - max(1, len(document.shelxfile.fvars))
    if offset < 1:
        return None
    text = document.text
    end = _END_INPUT.search(text)
    last_input_line = text.count('\n', 0, end.start()) - 1 if end else text.count('\n')
    items = document.items_in_lines(0, last_input_line)
    basf_count = sum(len(item.scale_factors) for item in items if isinstance(item, BASF))
    if offset <= basf_count:
        return f'BASF {offset}'
    offset -= basf_count
    if any(isinstance(item, SWAT) for item in items):
        return f'SWAT {offset}' if offset <= 2 else None
    # A literal zero still enables EXTI, so its parsed value cannot tell us whether it is present.
    if offset == 1 and _EXTI.search(text, 0, end.start() if end else len(text)):
        return 'EXTI'
    return None
