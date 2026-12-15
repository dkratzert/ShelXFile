"""SHELXL syntax highlighting for the optional GUI text editor.

Highlights instruction/restraint keywords (e.g. ``TITL``, ``CELL``, ``SADI``),
``REM`` comment lines, ``!`` inline comments (valid anywhere on a line per the
SHELXL manual), indented lines that are comments rather than ``=``-
continuations, and the ``=`` line-continuation marker.  Atom occupancies
and every value tied to a free variable (``10*m + p`` with ``abs(m) >= 2``,
wherever SHELXL accepts one -- see :data:`FVAR_CODE_PARAMETERS`) are shown
in bold green.

Adapted from the ``ShelxSyntaxHighlighter`` originally written for FinalCif
(https://github.com/dkratzert/FinalCif) by the same author, reusing this
project's own :data:`~shelxfile.shelx.shelx.SHX_CARDS` keyword list instead of
duplicating it.
"""

from __future__ import annotations

import re

from qtpy.QtGui import QColor, QFont, QSyntaxHighlighter, QTextCharFormat

from shelxfile.misc.misc import split_fvar_and_parameter
from shelxfile.shelx.shelx import SHX_CARDS

#: SHELXL instruction keywords, deduplicated and stripped of the padding
#: spaces ``SHX_CARDS`` uses internally for fixed-width comparisons.
SHELX_KEYWORDS = frozenset(keyword.strip() for keyword in SHX_CARDS)

_FLOAT = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?'

_TOKEN = re.compile(r'\S+')

#: ``name sfac x y z sof``: group 1 is everything before the occupancy, group 2
#: the occupancy itself (which also encodes the free variable number).
_ATOM_OCCUPANCY = re.compile(rf'^(\S+\s+\d+\s+(?:{_FLOAT}\s+){{3}})({_FLOAT})(?=\s|$)')

#: ``name sfac x y z``: the minimum an atom line has.
_ATOM_LINE = re.compile(rf'^\S+\s+\d+(?:\s+{_FLOAT}){{3}}(?=\s|$)')

#: Token positions (keyword = 0) of the parameters SHELXL accepts as
#: ``10*m + p`` free variable codes on instruction lines.  Atom lines take
#: them in every parameter after the SFAC number.
FVAR_CODE_PARAMETERS: dict[str, frozenset[int]] = {
    'AFIX': frozenset({3, 4}),  # AFIX mn d sof U
    'HFIX': frozenset({2}),     # HFIX mn U d
    'PART': frozenset({2}),     # PART n sof
    'DFIX': frozenset({1}),     # DFIX d s
    'DANG': frozenset({1}),     # DANG d s
    'CHIV': frozenset({1}),     # CHIV V s
}


def is_free_variable_code(token: str) -> bool:
    """Whether *token* is a ``10*m + p`` code referencing free variable ``abs(m) >= 2``."""
    try:
        value = float(token)
    except ValueError:
        return False
    fvar, _ = split_fvar_and_parameter(value)
    return abs(fvar) >= 2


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

    @staticmethod
    def _strip_inline_comment(text: str) -> str:
        """Return *text* up to (excluding) a '!' comment, if any.

        Per the SHELXL manual, "All characters following '!' ... in an
        instruction line are ignored", so a trailing '=' continuation marker
        must be detected *before* any '!' comment on the same line.
        """
        bang_pos = text.find('!')
        return text if bang_pos == -1 else text[:bang_pos]

    def _ends_with_continuation_marker(self, text: str) -> bool:
        """Whether *text* is a '='-terminated continuation line, ignoring
        any trailing '!' comment."""
        return self._strip_inline_comment(text).rstrip().endswith('=')

    def _is_continuation_line(self) -> bool:
        """Whether the current block continues a preceding '='-terminated line.

        Reads the previous block's own text directly (rather than relying on
        ``previousBlockState()``) since that stays reliable across the
        multiple internal reformat passes Qt may perform on a block.
        """
        prev_block = self.currentBlock().previous()
        return prev_block.isValid() and self._ends_with_continuation_marker(prev_block.text())

    def _continuation_root_keyword(self) -> str:
        """Return the upper-cased first word of the line that started the
        current '='-continuation chain (the "root" instruction line), or ''
        if that root line is empty/unavailable.

        A continuation chain can itself span several '='-terminated lines,
        so this walks back to the earliest block in the unbroken chain.
        """
        block = self.currentBlock().previous()
        while True:
            earlier = block.previous()
            if earlier.isValid() and self._ends_with_continuation_marker(earlier.text()):
                block = earlier
            else:
                break
        root_stripped = block.text().strip()
        return root_stripped.split(None, 1)[0].upper() if root_stripped else ''

    def highlightBlock(self, text: str) -> None:
        stripped = text.strip()
        if not stripped:
            return

        leading_ws = len(text) - len(text.lstrip())
        is_continuation = self._is_continuation_line()

        # ---------- Indented lines that are not continuations are comments
        # (per the SHELXL manual: "Other lines beginning with spaces are
        # treated as comments"). A line following a trailing '=' is a real
        # continuation of the previous instruction, not a comment - it is
        # colored the same as the line it continues, as if there was no
        # line break at all. ----------

        if leading_ws > 0 and not is_continuation:
            self.setFormat(0, len(text), self.comment_format)
            return

        if is_continuation:
            root_word = self._continuation_root_keyword()
            if root_word == 'REM':
                self.setFormat(0, len(text), self.comment_format)
            elif root_word == 'FVAR':
                self.setFormat(0, len(text), self.occupancy_format)
            elif root_word.split('_', 1)[0] in SHELX_KEYWORDS:
                self.setFormat(0, len(text), self.value_format)
            else:
                # ---------- Continued atom line: every value is a U ----------
                self._mark_free_variable_codes(text, lambda index: True)
        else:
            first_word = stripped.split(None, 1)[0]
            upper_word = first_word.upper()

            # ---------- Comments ----------

            if upper_word == 'REM':
                self.setFormat(0, len(text), self.comment_format)
                return

            # ---------- Keywords (restraint names may carry a residue-class
            # suffix, e.g. SADI_CCF3, so only the part before '_' is matched). ----------

            base_keyword = upper_word.split('_', 1)[0]
            if base_keyword in SHELX_KEYWORDS:
                self.setFormat(leading_ws, len(base_keyword), self.keyword_format)

                # ---------- Rest of the line following the keyword ----------

                rest_start = leading_ws + len(upper_word)
                if rest_start < len(text):
                    rest_format = self.occupancy_format if base_keyword == 'FVAR' else self.value_format
                    self.setFormat(rest_start, len(text) - rest_start, rest_format)
                positions = FVAR_CODE_PARAMETERS.get(base_keyword)
                if positions:
                    self._mark_free_variable_codes(text, positions.__contains__)
            else:
                # ---------- Atom line: highlight the occupancy and every
                # value tied to a free variable ----------

                match = _ATOM_OCCUPANCY.match(text)
                if match:
                    self.setFormat(match.start(2), len(match.group(2)), self.occupancy_format)
                if _ATOM_LINE.match(text):
                    self._mark_free_variable_codes(text, lambda index: index >= 2)

        # ---------- Line continuation (ignoring any trailing '!' comment) ----------

        stripped_before_comment = self._strip_inline_comment(text).rstrip()
        if stripped_before_comment.endswith('='):
            self.setFormat(len(stripped_before_comment) - 1, 1, self.continuation_format)

        # ---------- Trailing '!' comment (anywhere on the line) ----------

        bang_pos = text.find('!')
        if bang_pos != -1:
            self.setFormat(bang_pos, len(text) - bang_pos, self.comment_format)

        self.setCurrentBlockState(0)

    def _mark_free_variable_codes(self, text: str, takes_code) -> None:
        """Give every free variable code at a token index accepted by
        *takes_code* the occupancy format, ignoring a ``!`` comment."""
        for index, match in enumerate(_TOKEN.finditer(self._strip_inline_comment(text))):
            if takes_code(index) and is_free_variable_code(match.group()):
                self.setFormat(match.start(), len(match.group()), self.occupancy_format)
