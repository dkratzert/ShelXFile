"""A plain-text editor with a column selection mode like the one in PyCharm.

The column selection is a block: one caret, and optionally one selected
range, on each of a number of lines.  Columns may lie beyond the end of a
line; such a line is padded with spaces when text is put there.

Wrapped lines are kept apart: a block holds either the first lines of the
instructions it spans or their continuation lines, whichever it started on.
"""

from __future__ import annotations

import re
import sys
from collections.abc import Callable
from typing import NamedTuple

from qtpy.QtCore import QMimeData, QPoint, QRectF, Qt, Signal
from qtpy.QtGui import (
    QColor,
    QFontMetricsF,
    QKeyEvent,
    QKeySequence,
    QPainter,
    QPalette,
    QTextBlock,
    QTextCursor,
)
from qtpy.QtWidgets import QApplication, QPlainTextEdit, QWidget

__all__ = ['ColumnTextEdit']

_TAB_WIDTH = 4
_WORD = re.compile(r'\S+')  # a whole SHELXL value such as -0.00210


class _Span(NamedTuple):
    """The selection on one line; the caret is at ``head``."""

    anchor: int
    head: int

    @property
    def start(self) -> int:
        return min(self)

    @property
    def end(self) -> int:
        return max(self)


def _qt_length(text: str) -> int:
    """Length of *text* in the UTF-16 units Qt counts positions in."""
    return len(text.encode('utf-16-le')) // 2


class ColumnTextEdit(QPlainTextEdit):
    """A :class:`QPlainTextEdit` with a switchable column selection mode."""

    column_mode_changed = Signal(bool)

    def __init__(self, parent: QWidget | None = None, *,
                 line_continues: Callable[[str], bool] = lambda line: False) -> None:
        """
        :param line_continues: whether a line is wrapped onto the next one.
        """
        super().__init__(parent)
        self._line_continues = line_continues
        self._column_mode = False
        self._carets: dict[int, _Span] = {}  # line number -> selection
        self._head_line = 0
        self._moving_cursor = False
        self._normal_cursor_width = self.cursorWidth()
        # undo depth -> block selection, so that undo brings the carets back
        self._undo_states: dict[int, tuple[int, dict[int, _Span]]] = {}
        self.cursorPositionChanged.connect(self._follow_text_cursor)

    @property
    def column_mode(self) -> bool:
        return self._column_mode

    @property
    def column(self) -> int:
        """Column of the caret on the text cursor's line."""
        span = self._carets.get(self._head_line)
        return 0 if span is None else span.head

    @property
    def caret_lines(self) -> list[int]:
        return sorted(self._carets)

    def set_column_mode(self, enabled: bool) -> None:
        if self._column_mode == enabled:
            return
        self._column_mode = enabled
        if enabled:
            self._normal_cursor_width = self.cursorWidth()
            self.setCursorWidth(0)
            self._convert_text_selection()
        else:
            self.setCursorWidth(self._normal_cursor_width)
            self._carets.clear()
            self._undo_states.clear()
        self.column_mode_changed.emit(enabled)
        self._repaint()

    def selected_text(self) -> str:
        """The selected block, one line per caret, empty if nothing is selected."""
        if not self._has_selection():
            return ''
        return '\n'.join(
            self._block(line).text()[span.start:span.end].ljust(span.end - span.start)
            for line, span in sorted(self._carets.items())
        )

    # ------------------------------------------------------------ selection

    def _convert_text_selection(self) -> None:
        cursor = self.textCursor()
        anchor = QTextCursor(cursor)
        anchor.setPosition(cursor.anchor())
        anchor_line, anchor_column = anchor.blockNumber(), anchor.positionInBlock()
        head_line, head_column = cursor.blockNumber(), cursor.positionInBlock()
        # A selection of whole lines ends at the start of the line below them.
        if anchor_column == head_column == 0 and anchor_line != head_line:
            top, bottom = sorted((anchor_line, head_line))
            anchor_line, head_line = top, bottom - 1
        self._select_block((anchor_line, anchor_column), (head_line, head_column))

    def _select_block(self, anchor: tuple[int, int], head: tuple[int, int]) -> None:
        (anchor_line, anchor_column), (head_line, head_column) = anchor, head
        lines = self._lines_between(anchor_line, head_line)
        nearest_head = min(lines, key=lambda line: abs(line - head_line))
        self._show(nearest_head, dict.fromkeys(lines, _Span(anchor_column, head_column)))

    def _is_continuation(self, line: int) -> bool:
        return line > 0 and self._line_continues(self._block(line - 1).text())

    def _lines_between(self, anchor_line: int, other_line: int) -> list[int]:
        """The lines of a block, all wrapped or unwrapped like *anchor_line*."""
        wrapped = self._is_continuation(anchor_line)
        return [line for line in range(min(anchor_line, other_line),
                                       max(anchor_line, other_line) + 1)
                if self._is_continuation(line) == wrapped]

    def _next_line_alike(self, line: int, delta: int) -> int:
        """The closest line towards *delta* that is wrapped like *line*, if any."""
        wrapped = self._is_continuation(line)
        candidate = line + delta
        while 0 <= candidate < self.blockCount():
            if self._is_continuation(candidate) == wrapped:
                return candidate
            candidate += delta
        return line

    def _anchor_line(self) -> int:
        first, last = min(self._carets), max(self._carets)
        return last if self._head_line == first else first

    def _has_selection(self) -> bool:
        return any(span.anchor != span.head for span in self._carets.values())

    def _show(self, head_line: int, carets: dict[int, _Span]) -> None:
        """Make *carets* current and keep the hidden text cursor on *head_line*."""
        self._head_line = head_line
        self._carets = carets
        block = self._block(head_line)
        cursor = QTextCursor(block)
        cursor.setPosition(block.position() + min(carets[head_line].head, block.length() - 1))
        self._moving_cursor = True
        try:
            self.setTextCursor(cursor)
        finally:
            self._moving_cursor = False
        self._repaint()

    def _follow_text_cursor(self) -> None:
        """Somebody else moved the cursor: continue with a single caret there."""
        if not self._column_mode or self._moving_cursor:
            return
        cursor = self.textCursor()
        column = cursor.positionInBlock()
        self._head_line = cursor.blockNumber()
        self._carets = {self._head_line: _Span(column, column)}
        self._repaint()

    def _extend_lines(self, delta: int) -> None:
        head_line = self._next_line_alike(self._head_line, delta)
        span = self._carets[self._head_line]
        lines = self._lines_between(self._anchor_line(), head_line)
        self._show(head_line, {line: self._carets.get(line, span) for line in lines})

    def _move_lines(self, delta: int) -> None:
        # A single caret can go anywhere; a block stays on lines of its kind.
        if len(self._carets) == 1:
            line = self._head_line
            targets = {line: max(0, min(line + delta, self.blockCount() - 1))}
        else:
            targets = {line: self._next_line_alike(line, delta) for line in self._carets}
            if any(line == target for line, target in targets.items()):
                targets = {line: line for line in self._carets}
        self._show(targets[self._head_line],
                   {targets[line]: _Span(span.head, span.head)
                    for line, span in self._carets.items()})

    def _move_carets(self, target: Callable[[int, _Span], int], *, select: bool) -> None:
        carets = {}
        for line, span in self._carets.items():
            head = max(0, target(line, span))
            carets[line] = _Span(span.anchor if select else head, head)
        self._show(self._head_line, carets)

    def _select_all(self) -> None:
        last_line = self.blockCount() - 1
        width = max(self._block(line).length() - 1 for line in range(last_line + 1))
        self._select_block((0, 0), (last_line, width))

    # -------------------------------------------------------------- editing

    def _type(self, text: str) -> None:
        self._replace({line: (span.start, span.end, text)
                       for line, span in self._carets.items()})

    def _delete(self, offset: int) -> None:
        """Delete the selection, or else the character at caret + *offset*."""
        if self._has_selection():
            self._type('')
            return
        edits = {}
        for line, span in self._carets.items():
            start = max(0, span.head + offset)
            end = span.head if offset else span.head + 1
            edits[line] = (start, end, '')
        self._replace(edits)

    def _replace(self, edits: dict[int, tuple[int, int, str]]) -> None:
        """Replace columns ``start:end`` of each line in *edits* as one undo step."""
        if self.isReadOnly():
            return
        self._remember_carets()
        group = QTextCursor(self.document())
        self._moving_cursor = True
        group.beginEditBlock()
        try:
            for line, (start, end, text) in edits.items():
                self._replace_in_line(line, start, end, text)
        finally:
            group.endEditBlock()
            self._moving_cursor = False
        carets = {}
        for line, (start, _, text) in edits.items():
            column = start + _qt_length(text)
            carets[line] = _Span(column, column)
        self._show(self._head_line, carets)
        self._remember_carets()

    def _replace_in_line(self, line: int, start: int, end: int, text: str) -> None:
        block = self._block(line)
        length = block.length() - 1
        cursor = QTextCursor(block)
        cursor.setPosition(block.position() + min(start, length))
        cursor.setPosition(block.position() + min(end, length),
                           QTextCursor.MoveMode.KeepAnchor)
        if text:
            cursor.insertText(' ' * max(0, start - length) + text)
        else:
            cursor.removeSelectedText()

    def _remember_carets(self) -> None:
        depth = self.document().availableUndoSteps()
        self._undo_states[depth] = (self._head_line, dict(self._carets))

    def _undo_or_redo(self, action: Callable[[], None]) -> None:
        self._moving_cursor = True
        try:
            action()
        finally:
            self._moving_cursor = False
        state = self._undo_states.get(self.document().availableUndoSteps())
        if state is not None and max(state[1]) < self.blockCount():
            self._show(*state)
        else:
            self._follow_text_cursor()

    def _copy(self) -> None:
        if self._has_selection():
            QApplication.clipboard().setText(self.selected_text())

    def _cut(self) -> None:
        if self._has_selection() and not self.isReadOnly():
            self._copy()
            self._type('')

    def insertFromMimeData(self, source: QMimeData) -> None:
        """Paste one line at every caret, or one line of a block per caret."""
        lines = source.text().splitlines()
        if not self._column_mode or (len(lines) > 1 and len(self._carets) == 1):
            super().insertFromMimeData(source)
            return
        if lines:
            self._replace({
                line: (span.start, span.end, lines[index % len(lines)])
                for index, (line, span) in enumerate(sorted(self._carets.items()))
            })

    def inputMethodEvent(self, event) -> None:
        # Dead keys (accents, ~, ^) arrive here rather than as key presses.
        if self._column_mode and event.commitString():
            self._type(event.commitString())
            event.accept()
            return
        super().inputMethodEvent(event)

    # ------------------------------------------------------------- keyboard

    @staticmethod
    def _is_word_movement(event: QKeyEvent) -> bool:
        if event.key() not in (Qt.Key.Key_Left, Qt.Key.Key_Right):
            return False
        modifiers = event.modifiers() & ~(Qt.KeyboardModifier.KeypadModifier
                                          | Qt.KeyboardModifier.ShiftModifier)
        # On macOS, Qt calls the Control key Meta; its Control is Command.
        control = (Qt.KeyboardModifier.MetaModifier if sys.platform == 'darwin'
                   else Qt.KeyboardModifier.ControlModifier)
        return modifiers in (control, Qt.KeyboardModifier.AltModifier)

    def _word_column(self, line: int, column: int, *, left: bool) -> int:
        """The start of the word before or after *column*, else the line's end."""
        starts = [match.start() for match in _WORD.finditer(self._block(line).text())]
        if left:
            return max((start for start in starts if start < column), default=0)
        return min((start for start in starts if start > column),
                   default=max(column, self._text_end(line)))

    def _move_by_word(self, *, left: bool, select: bool) -> None:
        if self._column_mode:
            self._move_carets(
                lambda line, span: self._word_column(line, span.head, left=left),
                select=select)
            return
        cursor = self.textCursor()
        column = cursor.positionInBlock()
        target = self._word_column(cursor.blockNumber(), column, left=left)
        mode = (QTextCursor.MoveMode.KeepAnchor if select
                else QTextCursor.MoveMode.MoveAnchor)
        if target == column:  # nothing left on this line: cross to the next one
            cursor.movePosition(QTextCursor.MoveOperation.Left if left
                                else QTextCursor.MoveOperation.Right, mode)
        else:
            cursor.setPosition(cursor.block().position() + target, mode)
        self.setTextCursor(cursor)

    @staticmethod
    def _is_column_mode_shortcut(event: QKeyEvent) -> bool:
        control = Qt.KeyboardModifier.ControlModifier  # the Command key on macOS
        if sys.platform == 'darwin':
            if event.key() == Qt.Key.Key_A:
                return event.modifiers() == control | Qt.KeyboardModifier.AltModifier
            # PyCharm's Shift-Command-8; what Shift+8 yields depends on the layout.
            if event.key() in (Qt.Key.Key_8, Qt.Key.Key_Asterisk, Qt.Key.Key_ParenLeft):
                return event.modifiers() == control | Qt.KeyboardModifier.ShiftModifier
        return event.key() == Qt.Key.Key_Insert and event.modifiers() == (
            Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier)

    def keyPressEvent(self, event) -> None:
        if self._is_column_mode_shortcut(event):
            self.set_column_mode(not self._column_mode)
        elif self._is_word_movement(event):
            self._move_by_word(
                left=event.key() == Qt.Key.Key_Left,
                select=bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier))
        elif not self._column_mode or not self._handle_column_key(event):
            super().keyPressEvent(event)
            return
        event.accept()

    def _handle_column_key(self, event: QKeyEvent) -> bool:
        return (self._handle_command_key(event)
                or self._handle_navigation_key(event)
                or self._handle_editing_key(event))

    def _handle_command_key(self, event: QKeyEvent) -> bool:
        keys = QKeySequence.StandardKey
        commands = {
            keys.Undo: lambda: self._undo_or_redo(self.undo),
            keys.Redo: lambda: self._undo_or_redo(self.redo),
            keys.Copy: self._copy,
            keys.Cut: self._cut,
            keys.Paste: self.paste,
            keys.SelectAll: self._select_all,
        }
        for key, command in commands.items():
            if event.matches(key):
                command()
                return True
        return False

    def _handle_navigation_key(self, event: QKeyEvent) -> bool:
        key = event.key()
        # macOS flags the arrow keys as keypad keys.
        modifiers = event.modifiers() & ~Qt.KeyboardModifier.KeypadModifier
        shift = bool(modifiers & Qt.KeyboardModifier.ShiftModifier)
        plain = modifiers in (Qt.KeyboardModifier.NoModifier,
                              Qt.KeyboardModifier.ShiftModifier)
        keys = QKeySequence.StandardKey

        if key == Qt.Key.Key_Escape:
            self._select_block((self._head_line, self.column), (self._head_line, self.column))
        elif plain and key in (Qt.Key.Key_Up, Qt.Key.Key_Down):
            delta = -1 if key == Qt.Key.Key_Up else 1
            self._extend_lines(delta) if shift else self._move_lines(delta)
        elif plain and key in (Qt.Key.Key_Left, Qt.Key.Key_Right):
            self._move_sideways(left=key == Qt.Key.Key_Left, select=shift)
        elif (plain and key == Qt.Key.Key_Home
              or event.matches(keys.MoveToStartOfLine)
              or event.matches(keys.SelectStartOfLine)):
            self._move_carets(lambda line, span: 0, select=shift)
        elif (plain and key == Qt.Key.Key_End
              or event.matches(keys.MoveToEndOfLine)
              or event.matches(keys.SelectEndOfLine)):
            self._move_carets(lambda line, span: self._text_end(line), select=shift)
        else:
            return False
        return True

    def _move_sideways(self, *, left: bool, select: bool) -> None:
        if not select and self._has_selection():
            self._move_carets(lambda line, span: span.start if left else span.end,
                              select=False)
        else:
            delta = -1 if left else 1
            self._move_carets(lambda line, span: span.head + delta, select=select)

    def _handle_editing_key(self, event: QKeyEvent) -> bool:
        if event.key() == Qt.Key.Key_Backspace:
            self._delete(-1)
        elif event.key() == Qt.Key.Key_Delete:
            self._delete(0)
        elif (event.key() == Qt.Key.Key_Tab
              and event.modifiers() == Qt.KeyboardModifier.NoModifier):
            self._type(' ' * (_TAB_WIDTH - self.column % _TAB_WIDTH))
        elif self._is_typing(event):
            self._type(event.text())
        else:
            return False
        return True

    @staticmethod
    def _is_typing(event: QKeyEvent) -> bool:
        blocked = Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier
        if sys.platform != 'darwin':  # Option types [ ] { } | ~ on many Mac layouts
            blocked |= Qt.KeyboardModifier.AltModifier
        return event.text().isprintable() and event.text() != '' and not event.modifiers() & blocked

    # ---------------------------------------------------------------- mouse

    def mousePressEvent(self, event) -> None:
        if not self._column_mode or event.button() != Qt.MouseButton.LeftButton:
            super().mousePressEvent(event)
            return
        head = self._location_at(event.position().toPoint())
        anchor = head
        if event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            anchor = (self._anchor_line(), self._carets[self._head_line].anchor)
        self._select_block(anchor, head)
        event.accept()

    def mouseDoubleClickEvent(self, event) -> None:
        if not self._column_mode:
            super().mouseDoubleClickEvent(event)
            return
        self.mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        if not self._column_mode or not event.buttons() & Qt.MouseButton.LeftButton:
            super().mouseMoveEvent(event)
            return
        anchor = (self._anchor_line(), self._carets[self._head_line].anchor)
        self._select_block(anchor, self._location_at(event.position().toPoint()))
        event.accept()

    def mouseReleaseEvent(self, event) -> None:
        if not self._column_mode or event.button() != Qt.MouseButton.LeftButton:
            super().mouseReleaseEvent(event)
            return
        event.accept()

    # ------------------------------------------------------------- geometry

    def _block(self, line: int) -> QTextBlock:
        return self.document().findBlockByNumber(line)

    def _text_end(self, line: int) -> int:
        return _qt_length(self._block(line).text().rstrip(' '))

    def _char_width(self) -> float:
        return QFontMetricsF(self.font()).horizontalAdvance(' ')

    def _location_at(self, point: QPoint) -> tuple[int, int]:
        """Line and column under *point*, which may be right of the line's end."""
        cursor = self.cursorForPosition(point)
        column = cursor.positionInBlock()
        if column == cursor.block().length() - 1:
            beyond = point.x() - self.cursorRect(cursor).left()
            column += max(0, round(beyond / self._char_width()))
        return cursor.blockNumber(), column

    def _column_rect(self, block: QTextBlock, column: int) -> QRectF:
        """A zero-width rectangle at *column* of *block*, in viewport coordinates."""
        length = block.length() - 1
        cursor = QTextCursor(block)
        cursor.setPosition(block.position() + min(column, length))
        rect = self.cursorRect(cursor)
        x = rect.left() + max(0, column - length) * self._char_width()
        return QRectF(x, rect.top(), 0, rect.height())

    def _repaint(self) -> None:
        self.viewport().update()

    def paintEvent(self, event) -> None:
        super().paintEvent(event)
        if not self._column_mode:
            return
        painter = QPainter(self.viewport())
        painter.setPen(self.palette().color(QPalette.ColorRole.Text))
        highlight = QColor(self.palette().color(QPalette.ColorRole.Highlight))
        highlight.setAlpha(80)
        block = self.firstVisibleBlock()
        while block.isValid():
            top = self.blockBoundingGeometry(block).translated(self.contentOffset()).top()
            if top > self.viewport().height():
                break
            span = self._carets.get(block.blockNumber())
            if span is not None:
                caret = self._column_rect(block, span.head)
                anchor = self._column_rect(block, span.anchor)
                painter.fillRect(caret.united(anchor) if span.anchor != span.head else caret,
                                 highlight)
                painter.drawLine(caret.topLeft(), caret.bottomLeft())
            block = block.next()
