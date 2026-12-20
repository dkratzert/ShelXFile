"""SHELXL syntax highlighting for the optional GUI text editor.

Highlights instruction/restraint keywords (e.g. ``TITL``, ``CELL``, ``SADI``),
``REM`` comment lines, ``!`` inline comments (valid anywhere on a line per the
SHELXL manual), indented lines that are comments rather than ``=``-
continuations, and the ``=`` line-continuation marker. Atom occupancies
and free-variable references are shown in bold green.

Adapted from the ``ShelxSyntaxHighlighter`` originally written for FinalCif
(https://github.com/dkratzert/FinalCif) by the same author, reusing this
project's own :data:`~shelxfile.shelx.shelx.SHX_CARDS` keyword list instead of
duplicating it.
"""

from __future__ import annotations

import re

from qtpy.QtGui import QColor, QFont, QSyntaxHighlighter, QTextCharFormat

from shelxfile.edit.free_variables import data_tokens, free_variable_reference
from shelxfile.shelx.shelx import SHX_CARDS

#: SHELXL instruction keywords, deduplicated and stripped of the padding
#: spaces ``SHX_CARDS`` uses internally for fixed-width comparisons.
SHELX_KEYWORDS = frozenset(keyword.strip() for keyword in SHX_CARDS)

_FLOAT = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?'

#: ``name sfac x y z sof``: group 1 is everything before the occupancy, group 2
#: the occupancy itself (which also encodes the free variable number).
_ATOM_OCCUPANCY = re.compile(rf'^(\S+\s+\d+\s+(?:{_FLOAT}\s+){{3}})({_FLOAT})(?=\s|[=!]|\Z)')

#: ``name sfac [x y z]``: an atom line needs coordinates unless it is continued.
_ATOM_LINE = re.compile(rf'^\S+\s+\d+(?P<coordinates>(?:\s+{_FLOAT}){{3}})?(?=\s|[=!]|\Z)')
_BLOCK_KINDS = {keyword: i for i, keyword in enumerate(sorted(SHELX_KEYWORDS), 2)}
_BLOCK_STATE_STRIDE = len(_BLOCK_KINDS) + 2


def _code_part(text: str) -> str:
    """*text* before a ``!`` comment, right-stripped.

    Per the SHELXL manual, "All characters following '!' ... in an
    instruction line are ignored", so a trailing '=' continuation marker
    must be detected *before* any '!' comment on the same line.
    """
    return text.partition('!')[0].rstrip()


def _continues(text: str) -> bool:
    """Whether *text* ends with a '=' continuation marker."""
    return _code_part(text).endswith('=')


def _token_count(text: str) -> int:
    return sum(1 for _ in data_tokens(text))


def _make_format(color: str | None = None, bold: bool = False) -> QTextCharFormat:
    """Build a QTextCharFormat."""
    fmt = QTextCharFormat()
    if color is not None:
        fmt.setForeground(QColor(color))
    if bold:
        fmt.setFontWeight(QFont.Weight.Bold)
    return fmt


class ShelxSyntaxHighlighter(QSyntaxHighlighter):
    """Syntax highlighter for SHELXL .ins/.res files."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)

        self.keyword_format = _make_format("#0057B7", bold=True)
        self.comment_format = _make_format("#808080")
        self.comment_format.setFontItalic(True)
        self.continuation_format = _make_format("#800080", bold=True)
        self.value_format = _make_format("#763127")
        self.occupancy_format = _make_format("#006400", bold=True)

    def _is_continuation_line(self) -> bool:
        """Whether the current block continues a preceding '='-terminated line.

        Reads the previous block's own text directly (rather than relying on
        ``previousBlockState()``) since that stays reliable across the
        multiple internal reformat passes Qt may perform on a block.
        """
        prev_block = self.currentBlock().previous()
        return prev_block.isValid() and _continues(prev_block.text())

    def _continuation_root(self) -> tuple[str, int]:
        """Return the root line and how many tokens precede this block."""
        block = self.currentBlock()
        offset = 0
        while True:
            earlier = block.previous()
            if not earlier.isValid() or not _continues(earlier.text()):
                return block.text(), offset
            offset += _token_count(earlier.text())
            block = earlier

    def highlightBlock(self, text: str) -> None:
        self.setCurrentBlockState(0)
        if not text.strip():
            return

        leading_ws = len(text) - len(text.lstrip())
        is_continuation = self._is_continuation_line()
        code = _code_part(text)
        continues = code.endswith('=')

        # ---------- Indented lines that are not continuations are comments
        # (per the SHELXL manual: "Other lines beginning with spaces are
        # treated as comments"). A line following a trailing '=' is a real
        # continuation of the previous instruction, not a comment - it is
        # colored the same as the line it continues, as if there was no
        # line break at all. ----------

        if leading_ws > 0 and not is_continuation:
            self.setFormat(0, len(text), self.comment_format)
            return

        root, offset = self._continuation_root() if is_continuation else (text, 0)
        root_word = next(data_tokens(root), None)
        upper_word = root_word.group().upper() if root_word else ''
        base_keyword = upper_word.partition('_')[0]
        atom_match = _ATOM_LINE.match(root)
        is_atom = (base_keyword not in SHELX_KEYWORDS and atom_match is not None
                   and (atom_match['coordinates'] is not None or is_continuation or continues))
        if is_continuation:
            if base_keyword == 'REM':
                self.setFormat(0, len(text), self.comment_format)
            elif base_keyword == 'FVAR':
                self.setFormat(0, len(text), self.occupancy_format)
            elif base_keyword in SHELX_KEYWORDS:
                self.setFormat(0, len(text), self.value_format)
        else:
            if base_keyword == 'REM':
                self.setFormat(0, len(text), self.comment_format)
                return

            # ---------- Keywords (restraint names may carry a residue-class
            # suffix, e.g. SADI_CCF3, so only the part before '_' is matched). ----------

            if base_keyword in SHELX_KEYWORDS:
                self.setFormat(leading_ws, len(base_keyword), self.keyword_format)

                # ---------- Rest of the line following the keyword ----------

                rest_start = leading_ws + len(upper_word)
                if rest_start < len(text):
                    rest_format = self.occupancy_format if base_keyword == 'FVAR' else self.value_format
                    self.setFormat(rest_start, len(text) - rest_start, rest_format)
            elif is_atom:
                match = _ATOM_OCCUPANCY.match(text)
                if match:
                    self.setFormat(match.start(2), len(match.group(2)), self.occupancy_format)

        if is_atom or base_keyword in SHELX_KEYWORDS:
            for position, match in enumerate(data_tokens(text), offset):
                if free_variable_reference(None if is_atom else base_keyword, position, match.group()) is not None:
                    self.setFormat(match.start(), len(match.group()), self.occupancy_format)

        # ---------- Line continuation (ignoring any trailing '!' comment) ----------

        if continues:
            self.setFormat(len(code) - 1, 1, self.continuation_format)
            # Qt only reformats the next block if the continuation context changes.
            kind = 1 if is_atom else _BLOCK_KINDS.get(base_keyword, 0)
            next_offset = offset + _token_count(text)
            self.setCurrentBlockState(next_offset * _BLOCK_STATE_STRIDE + kind)

        # ---------- Trailing '!' comment (anywhere on the line) ----------

        bang_pos = text.find('!')
        if bang_pos != -1:
            self.setFormat(bang_pos, len(text) - bang_pos, self.comment_format)
