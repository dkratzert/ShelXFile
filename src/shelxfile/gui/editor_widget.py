"""A reusable Qt6/qtpy widget for viewing and editing SHELX ``.res``/``.ins``
files, backed by a :class:`~shelxfile.edit.document.ShelxDocument`.

The widget is a **pure view** (plan decision D-8b).  It renders what the
document gives it, reports what the user pointed at, and asks the document
to make changes; it never indexes the model's private line list and never
decides what a SHELXL instruction means.  All such knowledge lives in
``shelxfile.edit``, which is Qt-free and testable without a display.

Every mutation made through the widget's toolbar actions (add/delete atom,
add/delete restraint) goes through the document, which then regenerates the
text — so the model stays the single source of truth.

Free-hand text edits are only applied to the model when the user (or host
application) explicitly calls :meth:`ShelxEditorWidget.apply`.

This widget is designed to be embedded by a host application (e.g.
`Fastmolwidget <https://github.com/dkratzert/Fastmolwidget>`_) that renders
the same structure in 3D. Two hooks make that integration a single
``connect()`` call in each direction:

* :meth:`jump_to_atom` — a slot accepting an atom's
  ``fullname_short`` (e.g. ``"C1_1"``), which moves the cursor to that atom's
  line and highlights it. Fastmolwidget's ``MoleculeWidget.atomClicked``
  signal already emits this same string, so a host can simply do
  ``mol_widget.atomClicked.connect(editor.jump_to_atom)``.
* :attr:`atom_selected` — a signal emitting an atom's ``fullname_short``
  whenever the cursor moves onto that atom's line, so a host can highlight
  the same atom in its 3D view.
"""

from __future__ import annotations

import sys
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING

from qtpy.QtCore import QEvent, QObject, Qt, Signal
from qtpy.QtGui import (
    QColor,
    QContextMenuEvent,
    QFont,
    QFontMetricsF,
    QHelpEvent,
    QPainter,
    QPalette,
    QTextBlock,
    QTextCharFormat,
    QTextCursor,
)
from qtpy.QtWidgets import (
    QApplication,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSizePolicy,
    QTextEdit,
    QToolTip,
    QVBoxLayout,
    QWidget,
)

from shelxfile.atoms.atom import Atom
from shelxfile.edit import RefinementJob, ShelxDocument, restraint_keywords
from shelxfile.edit.free_variables import (
    FreeVariableReference,
    data_tokens,
    free_variable_reference,
    sump_parameter_name,
)
from shelxfile.gui.syntax_highlighter import ShelxSyntaxHighlighter
from shelxfile.shelx.cards import SUMP, Command, FVARs, Restraint

if TYPE_CHECKING:
    from shelxfile.edit.document import ResListItem
    from shelxfile.shelx.shelx import Shelxfile

__all__ = ['ShelxEditorWidget', 'ShelxEditorToolbar', 'AddAtomDialog', 'AddRestraintDialog', 'main']


class ColumnTextEdit(QPlainTextEdit):
    """A plain-text editor with an optional caret at one column on every line."""

    column_mode_changed = Signal(bool)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._column_mode = False
        self._column = 0
        self._columns: list[int] = []
        self._setting_cursor = False
        self.cursorPositionChanged.connect(self._sync_column_to_cursor)

    @property
    def column_mode(self) -> bool:
        return self._column_mode

    @property
    def column(self) -> int:
        return self._column

    def set_column_mode(self, enabled: bool) -> None:
        if self._column_mode == enabled:
            return
        if enabled:
            cursor = self.textCursor()
            cursor.clearSelection()
            self.setTextCursor(cursor)
            self._column = cursor.positionInBlock()
            self._columns = [self._column] * self.document().blockCount()
        self._column_mode = enabled
        if not enabled:
            self._columns.clear()
        self.column_mode_changed.emit(enabled)
        self._update_column_carets()

    def keyPressEvent(self, event) -> None:
        column_mode_shortcut = (
            Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier
        )
        if (event.key() == Qt.Key.Key_Insert
                and event.modifiers() == column_mode_shortcut):
            self.set_column_mode(not self._column_mode)
            event.accept()
            return

        if not self._column_mode:
            super().keyPressEvent(event)
            return

        if event.key() in (Qt.Key.Key_Left, Qt.Key.Key_Right):
            delta = -1 if event.key() == Qt.Key.Key_Left else 1
            self._columns = [max(0, column + delta) for column in self._columns]
            self._column = self._primary_column()
            self._place_primary_cursor()
            event.accept()
            return
        if (event.key() == Qt.Key.Key_End
                and event.modifiers() == Qt.KeyboardModifier.NoModifier):
            self._columns = [
                len(block.text().rstrip(' ').encode('utf-16-le')) // 2
                for block in self._iter_blocks()
            ]
            self._column = self._primary_column()
            self._place_primary_cursor()
            event.accept()
            return
        if (event.key() == Qt.Key.Key_Home
                and event.modifiers() == Qt.KeyboardModifier.NoModifier):
            self._columns = [0] * self.document().blockCount()
            self._column = 0
            self._place_primary_cursor()
            event.accept()
            return
        if event.key() in (Qt.Key.Key_Backspace, Qt.Key.Key_Delete):
            if self.isReadOnly():
                super().keyPressEvent(event)
                return
            self._delete_column(backspace=event.key() == Qt.Key.Key_Backspace)
            event.accept()
            return

        text = event.text()
        modifiers = event.modifiers()
        blocked_modifiers = (
            Qt.KeyboardModifier.ControlModifier
            | Qt.KeyboardModifier.MetaModifier
            | Qt.KeyboardModifier.AltModifier
        )
        if (text and not self.isReadOnly()
                and not modifiers & blocked_modifiers
                and not any(char in text for char in '\r\n\t')):
            self._insert_column_text(text)
            event.accept()
            return
        super().keyPressEvent(event)

    def paintEvent(self, event) -> None:
        super().paintEvent(event)
        if not self._column_mode:
            return

        viewport = self.viewport()
        assert viewport is not None
        painter = QPainter(viewport)
        pen = painter.pen()
        pen.setColor(self.palette().color(QPalette.ColorRole.Text))
        painter.setPen(pen)
        char_width = QFontMetricsF(self.font()).horizontalAdvance(' ')
        block = self.firstVisibleBlock()
        while block.isValid():
            geometry = self.blockBoundingGeometry(block).translated(self.contentOffset())
            if geometry.top() > viewport.height():
                break
            column = self._column_for_line(block.blockNumber())
            line_length = block.length() - 1
            cursor = QTextCursor(block)
            cursor.movePosition(
                QTextCursor.MoveOperation.Right,
                QTextCursor.MoveMode.MoveAnchor,
                min(column, line_length),
            )
            rect = self.cursorRect(cursor)
            x = rect.left() + max(0, column - line_length) * char_width
            if rect.bottom() >= 0 and rect.top() <= viewport.height():
                painter.drawLine(round(x), rect.top(), round(x), rect.bottom())
            block = block.next()

    def _sync_column_to_cursor(self) -> None:
        if self._column_mode and not self._setting_cursor:
            self._column = self.textCursor().positionInBlock()
            self._columns = [self._column] * self.document().blockCount()
            self._update_column_carets()

    def _place_primary_cursor(self) -> None:
        cursor = self.textCursor()
        block = cursor.block()
        self._column = self._column_for_line(block.blockNumber())
        cursor = QTextCursor(block)
        cursor.movePosition(
            QTextCursor.MoveOperation.Right,
            QTextCursor.MoveMode.MoveAnchor,
            min(self._column, block.length() - 1),
        )
        self._setting_cursor = True
        try:
            self.setTextCursor(cursor)
        finally:
            self._setting_cursor = False
        self._update_column_carets()

    def _insert_column_text(self, text: str) -> None:
        document = self.document()
        assert document is not None
        blocks = list(self._iter_blocks())
        primary_line = self.textCursor().blockNumber()
        group = QTextCursor(document)
        group.beginEditBlock()
        try:
            for block in reversed(blocks):
                column = self._column_for_line(block.blockNumber())
                cursor = QTextCursor(block)
                end = QTextCursor(block)
                end.movePosition(QTextCursor.MoveOperation.EndOfBlock)
                line_length = end.position() - block.position()
                target = min(column, line_length)
                cursor.movePosition(
                    QTextCursor.MoveOperation.Right,
                    QTextCursor.MoveMode.MoveAnchor,
                    target,
                )
                if line_length < column:
                    cursor.insertText(' ' * (column - line_length))
                cursor.insertText(text)
        finally:
            group.endEditBlock()

        width = len(text.encode('utf-16-le')) // 2
        self._columns = [column + width for column in self._columns]
        self._column = self._primary_column()
        self._restore_primary_line(primary_line)

    def _delete_column(self, *, backspace: bool) -> None:
        document = self.document()
        assert document is not None
        blocks = list(self._iter_blocks())
        primary_line = self.textCursor().blockNumber()
        group = QTextCursor(document)
        group.beginEditBlock()
        try:
            for block in reversed(blocks):
                column = self._column_for_line(block.blockNumber())
                target = column - 1 if backspace else column
                if target < 0:
                    continue
                end = QTextCursor(block)
                end.movePosition(QTextCursor.MoveOperation.EndOfBlock)
                if target >= end.position() - block.position():
                    continue
                cursor = QTextCursor(block)
                cursor.movePosition(
                    QTextCursor.MoveOperation.Right,
                    QTextCursor.MoveMode.MoveAnchor,
                    target,
                )
                cursor.deleteChar()
        finally:
            group.endEditBlock()

        if backspace:
            self._columns = [max(0, column - 1) for column in self._columns]
        self._column = self._primary_column()
        self._restore_primary_line(primary_line)

    def _restore_primary_line(self, line_number: int) -> None:
        document = self.document()
        assert document is not None
        block = document.findBlockByNumber(
            min(line_number, document.blockCount() - 1),
        )
        self._column = self._column_for_line(block.blockNumber())
        cursor = QTextCursor(block)
        cursor.movePosition(
            QTextCursor.MoveOperation.Right,
            QTextCursor.MoveMode.MoveAnchor,
            min(self._column, block.length() - 1),
        )
        self._setting_cursor = True
        try:
            self.setTextCursor(cursor)
        finally:
            self._setting_cursor = False
        self._update_column_carets()

    def _iter_blocks(self) -> Iterator[QTextBlock]:
        document = self.document()
        assert document is not None
        block = document.begin()
        while block.isValid():
            yield block
            block = block.next()

    def _column_for_line(self, line_number: int) -> int:
        if line_number >= len(self._columns):
            return self._column
        return self._columns[line_number]

    def _primary_column(self) -> int:
        return self._column_for_line(self.textCursor().blockNumber())

    def _update_column_carets(self) -> None:
        viewport = self.viewport()
        assert viewport is not None
        viewport.update()


class ShelxEditorToolbar(QWidget):
    """The action buttons of a :class:`ShelxEditorWidget`, as their own widget.

    Kept separate from the text area so a host can place it wherever it
    likes -- in its own control bar, say -- instead of having its width
    dictate how wide the editor pane has to be.  A SHELX line is at most
    80 characters, so an embedded editor wants to be about that wide, and
    a row of buttons is easily wider than that.

    By default :class:`ShelxEditorWidget` puts one of these above its text
    area; re-parent it (or hide it) to take it over.
    """

    def __init__(self, editor: ShelxEditorWidget,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._editor = editor
        # A row of buttons is exactly as tall as the buttons.  Without this
        # a host's vertical layout hands it a share of the leftover space
        # and the buttons end up floating in the middle of a white gap.
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)

        self.apply_button = QPushButton('Apply')
        self.add_atom_button = QPushButton('Add atom…')
        self.delete_atom_button = QPushButton('Delete selected atom(s)')
        self.add_restraint_button = QPushButton('Add restraint…')
        self.delete_restraint_button = QPushButton('Delete selected restraint')
        self.refine_button = QPushButton('Refine (SHELXL)')
        self.refine_button.setToolTip('Ctrl-click to refine all non-hydrogen atoms anisotropically.')

        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        for button in self.buttons:
            layout.addWidget(button)
        layout.addStretch(1)

        self.apply_button.clicked.connect(lambda: editor.apply())
        self.add_atom_button.clicked.connect(editor._on_add_atom_clicked)
        self.delete_atom_button.clicked.connect(editor.delete_selected_atoms)
        self.add_restraint_button.clicked.connect(editor._on_add_restraint_clicked)
        self.delete_restraint_button.clicked.connect(editor.delete_selected_restraint)
        self.refine_button.clicked.connect(editor._on_refine_clicked)

    @property
    def buttons(self) -> tuple[QPushButton, ...]:
        """Every action button, in display order."""
        return (
            self.apply_button, self.add_atom_button, self.delete_atom_button,
            self.add_restraint_button, self.delete_restraint_button,
            self.refine_button,
        )


class ShelxEditorWidget(QWidget):
    """
    A syntax-highlighted SHELX text editor bound to a :class:`ShelxDocument`.
    """

    #: Emitted with the (possibly new) :class:`Shelxfile` instance after a
    #: successful :meth:`apply`, or after any add/delete action.
    model_changed = Signal(object)

    #: Emitted with an error message and a 0-based line number (or -1 if
    #: unknown) whenever :meth:`apply` fails to parse the edited text.
    parse_error = Signal(str, int)

    #: Emitted with an atom's ``fullname_short`` (e.g. ``"C1_1"``) whenever
    #: the cursor moves onto that atom's line. Not emitted while
    #: :meth:`jump_to_atom` is programmatically moving the cursor, to avoid
    #: a feedback loop with a host's 3D viewer.
    atom_selected = Signal(str)

    #: Emitted right before SHELXL is started by :meth:`refine`.
    refine_started = Signal()

    #: Emitted with every raw line SHELXL writes to its console while
    #: :meth:`refine` runs (trailing newline included).
    refine_output = Signal(str)

    #: Emitted once SHELXL has stopped, after :attr:`refine_started`, with
    #: whether the refinement succeeded and, if not, why.
    refine_finished = Signal(bool, str)

    # Emitted from the refinement's worker thread; queued onto this one.
    _refine_line = Signal(str)
    _refine_done = Signal(object)

    def __init__(self, shelxfile: Shelxfile | ShelxDocument | None = None,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._document: ShelxDocument | None = None
        self._dirty_since_apply: bool = False
        self._updating_text: bool = False
        self._jumping: bool = False
        self._refine_job: RefinementJob | None = None
        self._build_ui()
        queued = Qt.ConnectionType.QueuedConnection
        self._refine_line.connect(self.refine_output, queued)
        self._refine_done.connect(self._on_refine_done, queued)
        if shelxfile is not None:
            self.set_shelxfile(shelxfile)

    # ------------------------------------------------------------------ UI

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)

        self.toolbar = ShelxEditorToolbar(self)
        layout.addWidget(self.toolbar)

        self.error_label = QLabel('')
        self.error_label.setStyleSheet('color: #a00000;')
        self.error_label.setWordWrap(True)
        self.error_label.hide()
        layout.addWidget(self.error_label)

        self.editor = ColumnTextEdit()
        self.editor.setFont(QFont('Courier New', 10))
        self.editor.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.highlighter = ShelxSyntaxHighlighter(self.editor.document())
        self.column_mode_label = QLabel(
            'Column editing is on (Alt+Shift+Insert to turn off)')
        self.column_mode_label.hide()
        layout.addWidget(self.column_mode_label)
        layout.addWidget(self.editor)

        self.editor.textChanged.connect(self._on_text_changed)
        self.editor.cursorPositionChanged.connect(self._on_cursor_position_changed)
        self.editor.column_mode_changed.connect(self.column_mode_label.setVisible)
        self.editor.viewport().installEventFilter(self)
        if sys.platform == 'darwin':
            self.refine_button.installEventFilter(self)
        self._set_actions_enabled(False)

    # Kept as attributes for hosts that wired themselves to the buttons
    # before the toolbar became a widget of its own.
    @property
    def apply_button(self) -> QPushButton:
        return self.toolbar.apply_button

    @property
    def add_atom_button(self) -> QPushButton:
        return self.toolbar.add_atom_button

    @property
    def delete_atom_button(self) -> QPushButton:
        return self.toolbar.delete_atom_button

    @property
    def add_restraint_button(self) -> QPushButton:
        return self.toolbar.add_restraint_button

    @property
    def delete_restraint_button(self) -> QPushButton:
        return self.toolbar.delete_restraint_button

    @property
    def refine_button(self) -> QPushButton:
        return self.toolbar.refine_button

    def _set_actions_enabled(self, enabled: bool) -> None:
        """Enable or disable everything that needs a bound document."""
        for button in self.toolbar.buttons:
            button.setEnabled(enabled)
        self.editor.setReadOnly(not enabled)

    def character_width(self, characters: int = 84) -> int:
        """The width this widget needs to show *characters* of its font.

        SHELXL writes at most 80 columns, so 84 is that plus a little.
        Includes the text area's frame, margins and vertical scrollbar,
        but deliberately **not** :attr:`toolbar` -- a row of buttons is
        wider than 84 characters, which is exactly why it can be taken out
        and placed elsewhere.
        """
        metrics = QFontMetricsF(self.editor.font())
        text = metrics.horizontalAdvance('0' * characters)
        document_margin = self.editor.document().documentMargin() * 2
        frame = self.editor.frameWidth() * 2
        scrollbar = self.editor.verticalScrollBar().sizeHint().width()
        margins = self.layout().contentsMargins()
        return round(text + document_margin + frame + scrollbar
                     + margins.left() + margins.right())

    # --------------------------------------------------------------- model

    @property
    def document(self) -> ShelxDocument | None:
        """The :class:`ShelxDocument` currently bound to this widget."""
        return self._document

    @property
    def shelxfile(self) -> Shelxfile | None:
        """The :class:`Shelxfile` model behind the bound document."""
        return None if self._document is None else self._document.shelxfile

    def set_document(self, document: ShelxDocument) -> None:
        """Bind *document* to this widget and refresh the text view from it."""
        self._abandon_refinement()
        self.editor.set_column_mode(False)
        if self._document is not None:
            self._document.unsubscribe(self._on_document_changed)
        self._document = document
        document.subscribe(self._on_document_changed)
        self._set_actions_enabled(True)
        self._hide_error()
        self._refresh_text_from_model(preserve_cursor=False)

    def set_shelxfile(self, shx: Shelxfile | ShelxDocument) -> None:
        """Bind a model (or a document) to this widget and refresh the view."""
        self.set_document(shx if isinstance(shx, ShelxDocument) else ShelxDocument(shx))

    def clear(self) -> None:
        """Unbind the current document and empty the view.

        A host that shows structures the editor cannot represent -- a CIF,
        an XYZ file -- calls this instead of leaving the previous file's
        text on screen, where editing it would apply to nothing.
        """
        self._abandon_refinement()
        if self._document is not None:
            self._document.unsubscribe(self._on_document_changed)
        self._document = None
        self.editor.set_column_mode(False)
        self._updating_text = True
        try:
            self.editor.clear()
        finally:
            self._updating_text = False
        self._dirty_since_apply = False
        self.editor.setExtraSelections([])
        self._set_actions_enabled(False)
        self._hide_error()

    def _on_document_changed(self, document: ShelxDocument) -> None:
        if document.change_origin is self:
            # Our own text, parsed and handed back: re-rendering it here
            # would reformat what the user is in the middle of typing.
            return
        self._refresh_text_from_model()

    def text(self) -> str:
        """The editor's current (possibly unapplied) text content."""
        return self.editor.toPlainText()

    @property
    def is_dirty(self) -> bool:
        """Whether the text was hand-edited since the last successful :meth:`apply`."""
        return self._dirty_since_apply

    # ------------------------------------------------------ text <-> model

    def _refresh_text_from_model(self, *, preserve_cursor: bool = True) -> None:
        if self._document is None:
            return
        cursor = self.editor.textCursor()
        block_no = cursor.blockNumber()
        column = cursor.positionInBlock()
        vscroll = self.editor.verticalScrollBar().value()

        self._updating_text = True
        try:
            self.editor.setPlainText(self._document.text)
        finally:
            self._updating_text = False
        self._dirty_since_apply = False

        if preserve_cursor:
            doc = self.editor.document()
            block = doc.findBlockByNumber(min(block_no, doc.blockCount() - 1))
            new_cursor = QTextCursor(block)
            new_cursor.movePosition(
                QTextCursor.MoveOperation.Right,
                QTextCursor.MoveMode.MoveAnchor,
                min(column, len(block.text())),
            )
            self.editor.setTextCursor(new_cursor)
            self.editor.verticalScrollBar().setValue(vscroll)

    def _selected_blocks(self) -> range:
        cursor = self.editor.textCursor()
        doc = self.editor.document()
        start = doc.findBlock(cursor.selectionStart()).blockNumber()
        end = doc.findBlock(cursor.selectionEnd()).blockNumber()
        return range(start, end + 1)

    def _selected_items(self) -> list[object]:
        """Whatever the document says sits on the selected lines."""
        if self._document is None:
            return []
        blocks = self._selected_blocks()
        return self._document.items_in_lines(blocks.start, blocks.stop - 1)

    # ------------------------------------------------------------- signals

    def _on_text_changed(self) -> None:
        if not self._updating_text:
            self._dirty_since_apply = True

    def _on_cursor_position_changed(self) -> None:
        if self._jumping or self._document is None:
            return
        item = self._document.item_at_line(self.editor.textCursor().blockNumber())
        if isinstance(item, Atom):
            self.atom_selected.emit(item.fullname_short)

    # ------------------------------------------------- free variable hover

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if (watched is self.refine_button and self.refine_button.isEnabled()
                and isinstance(event, QContextMenuEvent)
                and event.reason() == QContextMenuEvent.Reason.Mouse):
            # Cocoa normally delivers physical Control-click as a context-menu event.
            ctrl = (Qt.KeyboardModifier.ControlModifier
                    if QApplication.testAttribute(Qt.ApplicationAttribute.AA_MacDontSwapCtrlAndMeta)
                    else Qt.KeyboardModifier.MetaModifier)
            if event.modifiers() & ctrl:
                event.accept()
                self.refine(anis=True)
                return True
        if watched is self.editor.viewport() and event.type() == QEvent.Type.ToolTip:
            assert isinstance(event, QHelpEvent)
            text = self._free_variable_tooltip_at(event.pos())
            if text:
                QToolTip.showText(event.globalPos(), text, self.editor.viewport())
            else:
                QToolTip.hideText()
                event.ignore()
            return True
        return super().eventFilter(watched, event)

    def _free_variable_tooltip_at(self, pos) -> str | None:
        """The tooltip for the number under viewport position *pos*, if any."""
        cursor = self.editor.cursorForPosition(pos)
        block = cursor.block()
        column = cursor.positionInBlock()
        token = self._token_at(block.text(), column)
        if token is None:
            return None
        start, end = token
        left = QTextCursor(block)
        left.setPosition(block.position() + start)
        right = QTextCursor(block)
        right.setPosition(block.position() + end)
        if not self.editor.cursorRect(left).left() <= pos.x() <= self.editor.cursorRect(right).left():
            return None  # pointing past the end of the line
        return self.free_variable_tooltip(block.blockNumber(), start)

    @staticmethod
    def _token_at(text: str, column: int) -> tuple[int, int] | None:
        """Start and end of the whitespace-delimited token at *column*,
        ignoring a trailing ``!`` comment."""
        for match in data_tokens(text):
            if match.start() <= column <= match.end():
                return match.start(), match.end()
        return None

    def free_variable_tooltip(self, line: int, column: int) -> str | None:
        """Describe a free-variable declaration or reference in the applied text."""
        document = self._document
        if document is None or self._dirty_since_apply:
            return None  # the line -> item map is only valid for applied text
        item = document.item_at_line(line)
        if not isinstance(item, (Atom, Command, Restraint, FVARs)):
            return None
        parameter = self._parameter_at(document, item, line, column)
        if parameter is None:
            return None
        position, token = parameter
        if isinstance(item, FVARs):
            return 'Overall scale factor (osf)' if position == 0 else f'Free variable {position + 1}'
        keyword = None if isinstance(item, Atom) else type(item).__name__
        reference = free_variable_reference(keyword, position, token)
        if reference is None:
            return None
        return self._describe_free_variable(document, reference, isinstance(item, SUMP))

    def _parameter_at(self, document: ShelxDocument, item: ResListItem,
                      line: int, column: int) -> tuple[int, str] | None:
        """Token at *line*, *column* and its logical position within *item*.

        Counted over all lines of the item, so a value on a ``=``
        continuation line keeps its place. On FVAR lines, skip the repeated keyword.
        """
        first = document.line_of(item)
        text_document = self.editor.document()
        if first is None or text_document is None:
            return None
        position = 0
        for number in range(first, line + 1):
            if document.item_at_line(number) is not item:
                continue
            text = text_document.findBlockByNumber(number).text()
            for match in data_tokens(text):
                token = match.group()
                if isinstance(item, FVARs) and token.upper() == 'FVAR':
                    continue
                if number == line and match.start() <= column < match.end():
                    return position, token
                position += 1
        return None

    @staticmethod
    def _describe_free_variable(document: ShelxDocument, reference: FreeVariableReference,
                                is_sump: bool) -> str:
        shx = document.shelxfile
        fvar, code, factor = reference
        number = abs(fvar)
        if number > len(shx.fvars):
            if is_sump:
                name = sump_parameter_name(number, document)
                if name is not None:
                    return f'Refinement parameter {number} ({name})'
            return f'Free variable {number} is not defined on FVAR'
        fv_value = shx.fvars[fvar]
        if code is None:
            return f'Free variable {number} = {fv_value:.3f}'
        if fvar > 0:
            formula = f'{factor:.3g} \u00d7 fv({fvar})'
            real = factor * fv_value
        else:
            formula = f'{factor:.3g} \u00d7 (1 \u2212 fv({number}))'
            real = factor * (1.0 - fv_value)
        return ('<p style="white-space:pre">'
                f'Free variable {number} = {fv_value:.3f}<br>'
                f'{code:.3f} = {formula} = <b>{real:.3f}</b></p>')

    # --------------------------------------------------------------- apply

    def apply(self, *, normalise: bool = True, coalesce: bool = False) -> bool:
        """
        Re-parse the current editor text into this widget's document.

        The model is replaced **in place** (see
        :meth:`ShelxDocument.apply_text`), so the document keeps its
        identity, its undo history and its observers: a step made before
        the call can still be undone, and another view bound to the same
        document stays bound. On success :attr:`model_changed` is emitted.
        On failure the text and the model are left untouched and
        :attr:`parse_error` is emitted together with an inline error
        message.

        :param normalise: regenerate the editor text from the model
            afterwards, so the formatting matches what the model would be
            written as. Turn this **off** for an editor that applies
            continuously while the user types, where reformatting the text
            under the cursor is not wanted.
        :param coalesce: fold the undo step into the previous one when
            that is also a text edit, so a burst of live edits does not
            bury the model-level steps beneath it.
        """
        if self._document is None:
            return False
        attempt = self._document.apply_text(
            self.editor.toPlainText(), coalesce=coalesce, origin=self)
        if attempt.document is None:
            self._show_error(attempt.error or 'Could not parse SHELX file.',
                             attempt.error_line)
            return False
        self._hide_error()
        self._dirty_since_apply = False
        if normalise:
            self._refresh_text_from_model()
        self.model_changed.emit(self._document.shelxfile)
        return True

    def _show_error(self, message: str, line_num: int) -> None:
        if line_num is not None and line_num >= 0:
            message = f'Line {line_num + 1}: {message}'
        self.error_label.setText(message)
        self.error_label.show()
        self.parse_error.emit(message, line_num if line_num is not None else -1)

    def _hide_error(self) -> None:
        self.error_label.hide()
        self.error_label.setText('')

    def _require_applied_model(self) -> bool:
        """Guard against mutating a model while the text has unapplied hand-edits."""
        if self._dirty_since_apply:
            self._show_error('Apply your text edits before adding or deleting atoms/restraints.', -1)
            return False
        return True

    # ---------------------------------------------------------------- atoms

    def _on_add_atom_clicked(self) -> None:
        if self._document is None or not self._require_applied_model():
            return
        dialog = AddAtomDialog(self._document, self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self._document.add_atom(**dialog.values())
            self.model_changed.emit(self._document.shelxfile)

    def delete_selected_atoms(self) -> bool:
        """Delete every :class:`Atom` touched by the current text selection.

        The document decides what else cannot survive the deletion; the
        widget only says which atoms the user pointed at.
        """
        if self._document is None or not self._require_applied_model():
            return False
        atoms = [item for item in self._selected_items() if isinstance(item, Atom)]
        if not atoms:
            return False
        self._document.delete_atoms(atoms)
        self.model_changed.emit(self._document.shelxfile)
        return True

    # ----------------------------------------------------------- restraints

    def _on_add_restraint_clicked(self) -> None:
        if self._document is None or not self._require_applied_model():
            return
        dialog = AddRestraintDialog(self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            line = dialog.instruction_line()
            if not line:
                return
            try:
                self._document.add_restraint(line)
            except ValueError as exc:
                self._show_error(str(exc), -1)
                return
            self.model_changed.emit(self._document.shelxfile)

    def delete_selected_restraint(self) -> bool:
        """Remove every :class:`Restraint` touched by the current selection.

        Removing a restraint never deletes atoms (plan decision D-9).
        """
        if self._document is None or not self._require_applied_model():
            return False
        restraints = [item for item in self._selected_items() if isinstance(item, Restraint)]
        if not restraints:
            return False
        for restraint in restraints:
            self._document.remove_card(restraint)
        self.model_changed.emit(self._document.shelxfile)
        return True

    # --------------------------------------------------------------- refine

    def refine(self, cycles: int | None = None, backup_before: bool = True,
               *, anis: bool = False) -> bool:
        """
        Start refining the model with SHELXL in the background.

        Returns at once: SHELXL runs on a worker thread
        (:meth:`RefinementJob.start`), so the GUI never waits for it.  While
        it runs the text is read-only and the toolbar is disabled -- a change
        made meanwhile would be thrown away by the result -- and its console
        output arrives line by line through :attr:`refine_output`, between
        :attr:`refine_started` and :attr:`refine_finished`.

        Any unapplied hand-edits are committed first, exactly as
        :meth:`apply` would.  On success the refined ``.res`` replaces the
        model as one undo step, the editor shows it and
        :attr:`model_changed` is emitted; on failure (no file path, no
        SHELXL executable, or a failed refinement) the document is left
        untouched and the error is shown via the inline error label.

        :param anis: add ``ANIS`` to this run's input to refine non-hydrogen
            atoms anisotropically.
        :returns: whether SHELXL was started.
        """
        if self._document is None or self.is_refining:
            return False
        if self._dirty_since_apply and not self.apply():
            return False
        try:
            job = self._document.prepare_refinement(
                cycles=cycles, backup_before=backup_before, anis=anis)
        except RuntimeError as exc:
            self.refine_started.emit()
            self._end_refinement(False, str(exc))
            return False
        self._refine_job = job
        self._set_actions_enabled(False)
        # is_refining is already True for whoever handles this.
        self.refine_started.emit()
        job.start(output=self._forward_refine_line, done=self._forward_refine_done)
        return True

    @property
    def is_refining(self) -> bool:
        """Whether a :meth:`refine` started here is still running."""
        return self._refine_job is not None

    # These two run on the worker thread: they only hand over to this one.
    def _forward_refine_line(self, line: str) -> None:
        try:
            self._refine_line.emit(line)
        except RuntimeError:
            pass  # the widget was deleted while SHELXL ran

    def _forward_refine_done(self, job: RefinementJob) -> None:
        try:
            self._refine_done.emit(job)
        except RuntimeError:
            pass

    def _on_refine_done(self, job: RefinementJob) -> None:
        if job is not self._refine_job:
            return  # abandoned: another document was bound meanwhile
        self._refine_job = None
        self._set_actions_enabled(self._document is not None)
        try:
            job.adopt()
        except RuntimeError as exc:
            self._end_refinement(False, str(exc))
            return
        self._hide_error()
        self.model_changed.emit(job.document.shelxfile)
        self.refine_finished.emit(True, '')

    def _end_refinement(self, success: bool, message: str) -> None:
        if not success:
            self._show_error(message, -1)
        self.refine_finished.emit(success, message)

    def _abandon_refinement(self) -> None:
        """Stop waiting for a running refinement; its result is discarded.

        SHELXL itself runs to the end and writes its files, but the model it
        was started on is no longer the one shown here.
        """
        if self._refine_job is None:
            return
        self._refine_job = None
        self.refine_finished.emit(
            False, 'Another model was loaded; the running refinement will not be loaded.')

    def _on_refine_clicked(self) -> None:
        ctrl = Qt.KeyboardModifier.ControlModifier
        if sys.platform == 'darwin':
            ctrl |= Qt.KeyboardModifier.MetaModifier
        self.refine(anis=bool(QApplication.keyboardModifiers() & ctrl))

    # -------------------------------------------- Fastmolwidget integration

    def jump_to_atom(self, fullname_short: str) -> bool:
        """
        Move the cursor to, and highlight, the line of the atom identified by
        *fullname_short* (e.g. ``"C1_1"``, as produced by
        :attr:`shelxfile.atoms.atom.Atom.fullname_short` and emitted by
        Fastmolwidget's ``MoleculeWidget.atomClicked`` signal).

        Intended to be connected directly to that signal, e.g.::

            mol_widget.atomClicked.connect(editor.jump_to_atom)

        :returns: ``True`` if the atom was found and the cursor moved,
                  ``False`` otherwise (unknown atom, or unapplied hand-edits
                  make the line map unreliable).
        """
        if self._document is None or self._dirty_since_apply:
            return False
        block_no = self._document.line_of_atom(fullname_short)
        if block_no is None:
            return False

        self._jumping = True
        try:
            doc = self.editor.document()
            block = doc.findBlockByNumber(block_no)
            cursor = QTextCursor(block)
            cursor.movePosition(QTextCursor.MoveOperation.EndOfBlock, QTextCursor.MoveMode.KeepAnchor)
            self.editor.setTextCursor(cursor)
            self.editor.centerCursor()
            self._highlight_line(block_no)
        finally:
            self._jumping = False
        return True

    def _highlight_line(self, block_no: int) -> None:
        """Give the line at *block_no* a temporary background highlight."""
        selection = QTextEdit.ExtraSelection()
        selection.format = QTextCharFormat()
        selection.format.setBackground(QColor('#fff2a8'))
        selection.format.setProperty(QTextCharFormat.Property.FullWidthSelection, True)
        doc = self.editor.document()
        cursor = QTextCursor(doc.findBlockByNumber(block_no))
        selection.cursor = cursor
        self.editor.setExtraSelections([selection])


class AddAtomDialog(QDialog):
    """Small dialog collecting the parameters for :meth:`ShelxDocument.add_atom`."""

    def __init__(self, document: ShelxDocument, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle('Add atom')
        self._document = document

        from qtpy.QtWidgets import QDoubleSpinBox, QLineEdit, QSpinBox

        self.name_edit = QLineEdit(document.unused_atom_name('C'))
        self.element_edit = QLineEdit('C')
        self.x_edit = QDoubleSpinBox()
        self.y_edit = QDoubleSpinBox()
        self.z_edit = QDoubleSpinBox()
        for spin in (self.x_edit, self.y_edit, self.z_edit):
            spin.setDecimals(6)
            spin.setRange(-10.0, 10.0)
        self.occupancy_edit = QDoubleSpinBox()
        self.occupancy_edit.setRange(0.0, 1.0)
        self.occupancy_edit.setValue(1.0)
        self.resi_edit = QSpinBox()
        self.resi_edit.setRange(0, 9999)
        self.part_edit = QSpinBox()
        self.part_edit.setRange(-9, 9)

        form = QFormLayout()
        form.addRow('Name', self.name_edit)
        form.addRow('Element', self.element_edit)
        form.addRow('x', self.x_edit)
        form.addRow('y', self.y_edit)
        form.addRow('z', self.z_edit)
        form.addRow('Occupancy', self.occupancy_edit)
        form.addRow('Residue number', self.resi_edit)
        form.addRow('Part', self.part_edit)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(buttons)

    def values(self) -> dict:
        """The dialog's contents as ``document.add_atom(**values())`` keyword arguments."""
        return {
            'name'       : self.name_edit.text().strip(),
            'coordinates': [self.x_edit.value(), self.y_edit.value(), self.z_edit.value()],
            'element'    : self.element_edit.text().strip() or 'C',
            'occupancy'  : self.occupancy_edit.value(),
            'resi'       : self.resi_edit.value(),
            'part'       : self.part_edit.value(),
        }


class AddRestraintDialog(QDialog):
    """Small dialog assembling a single restraint instruction line."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle('Add restraint')

        from qtpy.QtWidgets import QComboBox, QLineEdit

        self.keyword_combo = QComboBox()
        self.keyword_combo.addItems(restraint_keywords())
        self.params_edit = QLineEdit()
        self.params_edit.setPlaceholderText('e.g. 0.02 C1 C2 C1 C3')

        form = QFormLayout()
        form.addRow('Restraint', self.keyword_combo)
        form.addRow('Parameters / atoms', self.params_edit)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(buttons)

    def instruction_line(self) -> str:
        """The assembled instruction line, e.g. ``'SADI 0.02 C1 C2 C1 C3'``."""
        params = self.params_edit.text().strip()
        keyword = self.keyword_combo.currentText()
        return f'{keyword} {params}'.strip()


def _default_demo_file() -> Path | None:
    """Fall back to the bundled test resource, if this is a checkout of the repo."""
    candidate = Path(__file__).resolve().parents[3] / 'tests' / 'resources' / 'p21c.res'
    return candidate if candidate.exists() else None


def main(argv: list[str] | None = None) -> int:
    """
    Run :class:`ShelxEditorWidget` as a standalone window.

    Usage::

        python -m shelxfile.gui.editor_widget [path/to/file.res]

    If no path is given, the bundled ``tests/resources/p21c.res`` demo file is
    used when available. This entry point exists for manual smoke-testing of
    the widget during development; it is not part of the public API used by
    host applications (which should embed :class:`ShelxEditorWidget` directly).
    """
    import sys

    from qtpy.QtWidgets import QApplication, QMainWindow

    argv = sys.argv[1:] if argv is None else argv
    resfile = Path(argv[0]) if argv else _default_demo_file()
    if resfile is None or not resfile.exists():
        print('Usage: python -m shelxfile.gui.editor_widget <path/to/file.res>')
        return 1

    app = QApplication(sys.argv[:1])

    document = ShelxDocument.from_file(resfile, verbose=True)

    editor = ShelxEditorWidget(document)
    editor.model_changed.connect(lambda model: print(f'*** Model updated ({len(model.atoms)} atoms) ***'))
    editor.parse_error.connect(lambda message, line: print(f'*** Parse error: {message} ***'))
    editor.atom_selected.connect(lambda name: print(f'Selected atom: {name}'))

    window = QMainWindow()
    window.setWindowTitle(f'ShelxEditorWidget \u2014 {resfile}')
    window.setCentralWidget(editor)
    window.resize(900, 700)
    window.show()

    return app.exec()


if __name__ == '__main__':
    raise SystemExit(main())
