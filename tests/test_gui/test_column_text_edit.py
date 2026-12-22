"""Column selection mode of the editor's text area."""

from __future__ import annotations

import pytest

pytest.importorskip('qtpy')

from qtpy.QtCore import QPoint, Qt
from qtpy.QtGui import QKeySequence, QTextCursor
from qtpy.QtWidgets import QApplication

from shelxfile.gui.column_text_edit import ColumnTextEdit
from shelxfile.misc.misc import multiline_test

SHIFT = Qt.KeyboardModifier.ShiftModifier


@pytest.fixture
def editor(qtbot):
    widget = ColumnTextEdit()
    widget.setLineWrapMode(ColumnTextEdit.LineWrapMode.NoWrap)
    widget.resize(400, 300)
    qtbot.addWidget(widget)
    widget.show()
    return widget


def _start(editor, text, line=0, column=0, lines_down=0, width=0):
    """Column mode with a block of *width* starting at *line*, *column*."""
    editor.setPlainText(text)
    cursor = QTextCursor(editor.document().findBlockByNumber(line))
    cursor.setPosition(cursor.position() + column)
    editor.setTextCursor(cursor)
    editor.set_column_mode(True)
    for _ in range(lines_down):
        QApplication.processEvents()
        _press(editor, Qt.Key.Key_Down, SHIFT)
    for _ in range(width):
        _press(editor, Qt.Key.Key_Right, SHIFT)


def _press(editor, key, modifiers=Qt.KeyboardModifier.NoModifier):
    from qtpy.QtTest import QTest

    QTest.keyClick(editor, key, modifiers)


def test_typing_touches_only_the_selected_lines_without_gaps(qtbot, editor):
    _start(editor, 'abc\nabc\nabc', column=1, lines_down=1)

    qtbot.keyClicks(editor, 'XYZ')

    assert editor.toPlainText() == 'aXYZbc\naXYZbc\nabc'
    assert editor.cursorWidth() == 0
    editor.set_column_mode(False)
    assert editor.cursorWidth() > 0


def test_switching_on_turns_a_selection_into_a_block(qtbot, editor):
    editor.setPlainText('abcdef\nabcdef\nabcdef')
    cursor = QTextCursor(editor.document())
    cursor.setPosition(1)
    cursor.setPosition(editor.document().findBlockByNumber(1).position() + 4,
                       QTextCursor.MoveMode.KeepAnchor)
    editor.setTextCursor(cursor)
    editor.set_column_mode(True)

    assert editor.selected_text() == 'bcd\nbcd'
    qtbot.keyClicks(editor, '-')
    assert editor.toPlainText() == 'a-ef\na-ef\nabcdef'


def test_short_lines_are_padded(qtbot, editor):
    _start(editor, 'abcd\nx\nabcd', column=3, lines_down=2)

    qtbot.keyClicks(editor, 'Q')

    assert editor.toPlainText() == 'abcQd\nx  Q\nabcQd'


def test_delete_and_backspace(editor):
    _start(editor, 'abcd\nxyzw\npq', column=2, lines_down=1)

    _press(editor, Qt.Key.Key_Delete)
    assert editor.toPlainText() == 'abd\nxyw\npq'
    _press(editor, Qt.Key.Key_Backspace)
    assert editor.toPlainText() == 'ad\nxw\npq'


def test_delete_removes_the_selected_block(editor):
    _start(editor, 'abcd\nxyzw', column=1, lines_down=1, width=2)

    _press(editor, Qt.Key.Key_Delete)

    assert editor.toPlainText() == 'ad\nxw'


def test_plain_arrows_move_the_whole_block_of_carets(qtbot, editor):
    _start(editor, 'ab\nab\nab', lines_down=1)

    _press(editor, Qt.Key.Key_Down)
    _press(editor, Qt.Key.Key_Right)
    qtbot.keyClicks(editor, '!')

    assert editor.toPlainText() == 'ab\na!b\na!b'


def test_end_and_home_work_per_line(qtbot, editor):
    _start(editor, 'alpha  \nbeta \nx', column=1, lines_down=2)

    _press(editor, Qt.Key.Key_End)
    qtbot.keyClicks(editor, '!')
    assert editor.toPlainText() == 'alpha!  \nbeta! \nx!'
    _press(editor, Qt.Key.Key_Home)
    qtbot.keyClicks(editor, '$')
    assert editor.toPlainText() == '$alpha!  \n$beta! \n$x!'


def test_copy_and_paste_a_block(editor):
    _start(editor, 'ab..\ncd..', lines_down=1, width=2)

    editor.keyPressEvent(_standard_key(QKeySequence.StandardKey.Copy))
    assert QApplication.clipboard().text() == 'ab\ncd'
    _press(editor, Qt.Key.Key_End)
    editor.paste()

    assert editor.toPlainText() == 'ab..ab\ncd..cd'


def _standard_key(key):
    from qtpy.QtCore import QEvent
    from qtpy.QtGui import QKeyEvent

    combination = QKeySequence(key)[0]
    return QKeyEvent(QEvent.Type.KeyPress, combination.key(), combination.keyboardModifiers())


def test_undo_is_one_step_and_keeps_the_carets(qtbot, editor):
    _start(editor, 'ab\nab', column=1, lines_down=1)
    qtbot.keyClicks(editor, '!')

    editor.keyPressEvent(_standard_key(QKeySequence.StandardKey.Undo))

    assert editor.toPlainText() == 'ab\nab'
    assert editor.caret_lines == [0, 1]


_WRAPPED_ATOMS = ('C1 1 0.01 =\n   0.11\n'
                  'C2 1 0.02 =\n   0.22\n'
                  'C3 1 0.03')


@pytest.mark.parametrize('first_line, expected', [
    (0, 'C1 1 20.01 =\n   0.11\nC2 1 20.02 =\n   0.22\nC3 1 20.03'),
    (1, 'C1 1 0.01 =\n   0.211\nC2 1 0.02 =\n   0.222\nC3 1 0.03'),
])
def test_block_stays_on_the_first_or_the_continuation_lines(qtbot, editor,
                                                            first_line, expected):
    editor = ColumnTextEdit(line_continues=multiline_test)
    qtbot.addWidget(editor)
    _start(editor, _WRAPPED_ATOMS, line=first_line, column=5, lines_down=2 - first_line)

    qtbot.keyClicks(editor, '2')

    assert editor.toPlainText() == expected


@pytest.mark.parametrize('platform, modifier', [
    ('darwin', Qt.KeyboardModifier.AltModifier),
    ('darwin', Qt.KeyboardModifier.MetaModifier),
    ('linux', Qt.KeyboardModifier.ControlModifier),
])
def test_word_jump_moves_each_caret_to_its_own_word(qtbot, editor, monkeypatch,
                                                    platform, modifier):
    monkeypatch.setattr('sys.platform', platform)
    _start(editor, 'a -1.5 2\nabc 3 4', lines_down=1)

    _press(editor, Qt.Key.Key_Right, modifier)
    qtbot.keyClicks(editor, '!')
    assert editor.toPlainText() == 'a !-1.5 2\nabc !3 4'

    _press(editor, Qt.Key.Key_Left, modifier)
    _press(editor, Qt.Key.Key_Left, modifier)
    qtbot.keyClicks(editor, '?')
    assert editor.toPlainText() == '?a !-1.5 2\n?abc !3 4'


def test_word_jump_without_column_mode_selects_and_crosses_lines(editor):
    editor.setPlainText('a -1.5\nb')
    alt = Qt.KeyboardModifier.AltModifier

    _press(editor, Qt.Key.Key_Right, alt | SHIFT)
    assert editor.textCursor().selectedText() == 'a '
    for _ in range(3):
        _press(editor, Qt.Key.Key_Right, alt)

    assert editor.textCursor().blockNumber() == 1


def test_escape_leaves_one_caret(editor):
    _start(editor, 'ab\nab', lines_down=1)

    _press(editor, Qt.Key.Key_Escape)

    assert editor.column_mode
    assert editor.caret_lines == [1]


def test_read_only_is_respected(qtbot, editor):
    _start(editor, 'abcd\nxyzw', column=2, lines_down=1)
    editor.setReadOnly(True)

    qtbot.keyClicks(editor, 'Q')
    _press(editor, Qt.Key.Key_Delete)
    _press(editor, Qt.Key.Key_Backspace)

    assert editor.toPlainText() == 'abcd\nxyzw'


def test_mouse_drag_selects_a_block_reaching_beyond_short_lines(qtbot, editor):
    editor.setPlainText('abcdefgh\nx\nabcdefgh\nabcdefgh')
    editor.set_column_mode(True)

    def point(line, column):
        rect = editor._column_rect(editor.document().findBlockByNumber(line), column)
        return QPoint(round(rect.left()) + 1, round(rect.center().y()))

    qtbot.mousePress(editor.viewport(), Qt.MouseButton.LeftButton, pos=point(0, 2))
    _drag(editor, point(2, 5))
    qtbot.mouseRelease(editor.viewport(), Qt.MouseButton.LeftButton, pos=point(2, 5))

    assert editor.caret_lines == [0, 1, 2]
    assert editor.selected_text() == 'cde\n   \ncde'


def _drag(editor, position):
    from qtpy.QtCore import QEvent
    from qtpy.QtGui import QMouseEvent

    QApplication.sendEvent(editor.viewport(), QMouseEvent(
        QEvent.Type.MouseMove, position.toPointF(),
        editor.viewport().mapToGlobal(position).toPointF(),
        Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier))


@pytest.mark.parametrize('platform, toggles', [('darwin', True), ('linux', False)])
@pytest.mark.parametrize('key, extra_modifier', [
    (Qt.Key.Key_A, Qt.KeyboardModifier.AltModifier),
    (Qt.Key.Key_ParenLeft, SHIFT),
])
def test_mac_shortcuts(editor, monkeypatch, platform, toggles, key, extra_modifier):
    monkeypatch.setattr('sys.platform', platform)
    modifiers = Qt.KeyboardModifier.ControlModifier | extra_modifier

    _press(editor, key, modifiers)
    assert editor.column_mode is toggles
    _press(editor, key, modifiers)
    assert not editor.column_mode
