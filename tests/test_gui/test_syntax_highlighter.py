from __future__ import annotations

import pytest

from shelxfile.gui.syntax_highlighter import SHELX_KEYWORDS, ShelxSyntaxHighlighter

pytestmark = pytest.mark.usefixtures('qtbot')


@pytest.fixture
def editor(qtbot):
    from qtpy.QtWidgets import QPlainTextEdit
    widget = QPlainTextEdit()
    qtbot.addWidget(widget)
    widget.highlighter = ShelxSyntaxHighlighter(widget.document())
    return widget


def _format_at(editor, block_no: int, column: int):
    from qtpy.QtWidgets import QApplication
    QApplication.processEvents()
    block = editor.document().findBlockByNumber(block_no)
    for fmt_range in block.layout().formats():
        if fmt_range.start <= column < fmt_range.start + fmt_range.length:
            return fmt_range.format
    return block.charFormat()


def test_shelx_keywords_deduplicated_and_stripped():
    assert 'TITL' in SHELX_KEYWORDS
    assert 'REM' in SHELX_KEYWORDS
    # No entry should carry the internal fixed-width padding.
    assert all(kw == kw.strip() for kw in SHELX_KEYWORDS)


def test_keyword_line_is_highlighted(editor):
    editor.setPlainText('CELL 0.71073 10 10 10 90 90 90')
    fmt = _format_at(editor, 0, 1)
    assert fmt.foreground().color().name() == '#0057b7'
    assert fmt.fontWeight() > 50  # bold


def test_rem_line_is_comment(editor):
    editor.setPlainText('REM this is a comment')
    fmt = _format_at(editor, 0, 5)
    assert fmt.fontItalic()


def test_restraint_with_residue_class_suffix_is_highlighted(editor):
    editor.setPlainText('SADI_CCF3 0.02 C1 C2 C1 C3')
    fmt = _format_at(editor, 0, 1)
    assert fmt.foreground().color().name() == '#0057b7'


def test_indented_non_continuation_line_is_comment(editor):
    editor.setPlainText('CELL 0.71073 10 10 10 90 90 90\n   this looks like a comment')
    fmt = _format_at(editor, 1, 3)
    assert fmt.fontItalic()


def test_continuation_marker_is_highlighted(editor):
    editor.setPlainText('SADI 0.02 C1 C2 =\n C1 C3')
    fmt = _format_at(editor, 0, 16)  # the '=' character
    assert fmt.foreground().color().name() == '#800080'


def test_inline_bang_comment_is_highlighted(editor):
    editor.setPlainText('CELL 0.71073 10 10 10 90 90 90 ! a comment')
    bang_pos = len('CELL 0.71073 10 10 10 90 90 90 ')
    fmt = _format_at(editor, 0, bang_pos)
    assert fmt.fontItalic()


ATOM_LINE = 'C2    1    0.998587    0.662313    0.179177    11.00000    0.02091    0.01339 ='


def test_atom_occupancy_is_dark_green(editor):
    editor.setPlainText(ATOM_LINE)
    column = ATOM_LINE.index('11.00000')
    assert _format_at(editor, 0, column).foreground().color().name() == '#006400'
    assert _format_at(editor, 0, column + 7).foreground().color().name() == '#006400'
    assert _format_at(editor, 0, column).fontWeight() > 50  # bold


def test_atom_other_values_are_not_green(editor):
    editor.setPlainText(ATOM_LINE)
    for token in ('0.998587', '0.02091', 'C2'):
        fmt = _format_at(editor, 0, ATOM_LINE.index(token))
        assert fmt.foreground().color().name() != '#006400'


def test_negative_occupancy_code_is_dark_green(editor):
    line = 'H8A   2    1.073231    0.575486    0.064080   -21.00000   -1.20000'
    editor.setPlainText(line)
    assert _format_at(editor, 0, line.index('-21')).foreground().color().name() == '#006400'


def test_atom_u_continuation_line_is_not_green(editor):
    editor.setPlainText(ATOM_LINE + '\n     0.02865    0.01050   -0.00468    0.00254')
    assert _format_at(editor, 1, 8).foreground().color().name() != '#006400'


def test_fvar_values_are_dark_green(editor):
    editor.setPlainText('FVAR       0.22604   0.76052')
    assert _format_at(editor, 0, 12).foreground().color().name() == '#006400'
    assert _format_at(editor, 0, 0).foreground().color().name() == '#0057b7'
