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


GREEN = '#006400'


def _is_bold_green(fmt) -> bool:
    return fmt.foreground().color().name() == GREEN and fmt.fontWeight() > 50


def test_free_variable_codes_on_an_atom_line_are_bold_green(editor):
    line = 'C2    1    20.50000    0.662313    0.179177    11.00000    31.00000    0.01339 ='
    editor.setPlainText(line + '\n     0.02865   -41.00000   -0.00468    0.00254')
    assert _is_bold_green(_format_at(editor, 0, line.index('20.50000')))
    assert _is_bold_green(_format_at(editor, 0, line.index('31.00000')))
    assert not _is_bold_green(_format_at(editor, 0, line.index('0.662313')))
    assert not _is_bold_green(_format_at(editor, 0, line.index('0.01339')))
    assert _is_bold_green(_format_at(editor, 1, len('     0.02865   ')))
    assert not _is_bold_green(_format_at(editor, 1, 6))


@pytest.mark.parametrize(('line', 'token'), [
    ('PART 2 -31', '-31'),
    ('AFIX 43 0.93 21 -1.2', '21'),
    ('AFIX 43 0.93 11 31', '31'),
    ('HFIX 43 21 C1', '21'),
    ('DFIX 21 0.02 C1 C2', '21'),
    ('DFIX 19.5 0.02 C1 C2', '19.5'),
    ('DANG_CCF3 31 C1 C3', '31'),
    ('CHIV 21 0.1 C1', '21'),
    ('BEDE O1 C1 1.5 20.5 30.1 40.2', '30.1'),
    ('LONE O1 2 20.5 30.1 40.2 1.5', '40.2'),
    ('ABIN 2 3', '3'),
    ('SUMP 1 0.01 30.04 3', '3'),
])
def test_free_variable_codes_on_instruction_lines_are_bold_green(editor, line, token):
    editor.setPlainText(line)
    assert _is_bold_green(_format_at(editor, 0, line.rindex(token)))


@pytest.mark.parametrize(('line', 'token'), [
    ('PART 21', '21'),               # the part number, not a sof
    ('AFIX 43 21', '21'),            # d does not take a free variable
    ('DFIX 1.44 21 C1 C2', '21'),    # s does not take one either
    ('SADI 30.04 O1 C2 O1 C3 O1 C4', '30.04'),
    ('SUMP 1 0.01 30.04 3', '30.04'),  # a coefficient, not an index
    ('LONE O1 2 0.3 0.1 0.2 1.5 30.04', '30.04'),  # angle
    ('DFIX NaN 0.02 C1 C2', 'NaN'),
    ('AFIX 43 0.93 11 -1.2', '11'),  # m = 1 only fixes the value
    ('DFIX 21 0.02 C1 C2 ! 31', '31'),  # comment
])
def test_numbers_not_tied_to_a_free_variable_stay_plain(editor, line, token):
    editor.setPlainText(line)
    assert not _is_bold_green(_format_at(editor, 0, line.rindex(token)))


def test_free_variable_positions_continue_across_wrapped_instruction_lines(editor):
    editor.setPlainText('SUMP 1 0.01 22 2= ! comment\n 31 3 =\n 41 4 ! 5')
    for row in (1, 2):
        assert not _is_bold_green(_format_at(editor, row, 1))  # coefficient
        assert _is_bold_green(_format_at(editor, row, 4))  # index
    assert not _is_bold_green(_format_at(editor, 2, 8))  # comment


def test_editing_a_root_keyword_rehighlights_the_continued_parameter(editor):
    from qtpy.QtGui import QTextCursor

    editor.setPlainText('DFIX_4 =\n 21 C1 C2')
    assert _is_bold_green(_format_at(editor, 1, 1))
    cursor = QTextCursor(editor.document())
    cursor.setPosition(4, QTextCursor.MoveMode.KeepAnchor)
    cursor.insertText('SADI')
    assert not _is_bold_green(_format_at(editor, 1, 1))
