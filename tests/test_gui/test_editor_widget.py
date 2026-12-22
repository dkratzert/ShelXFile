"""The Qt editor widget, exercised as the pure view it is meant to be.

Every assertion here goes through the public API — :class:`ShelxDocument`
for the model side, the widget's signals and slots for the view side.
Nothing touches the model's private line list, which is precisely the
boundary ``tests/test_layering.py`` guards (plan decision D-8b).
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest
from qtpy.QtCore import Qt
from qtpy.QtWidgets import QVBoxLayout, QWidget

from shelxfile import Shelxfile
from shelxfile.edit import ShelxDocument
from shelxfile.gui.editor_widget import (
    AddAtomDialog,
    AddRestraintDialog,
    ShelxEditorToolbar,
    ShelxEditorWidget,
)

RESOURCE = 'tests/resources/p21c.res'


@pytest.fixture
def document() -> ShelxDocument:
    return ShelxDocument.from_file(RESOURCE)


@pytest.fixture
def shx(document) -> Shelxfile:
    return document.shelxfile


@pytest.fixture
def widget(qtbot, document) -> ShelxEditorWidget:
    w = ShelxEditorWidget(document)
    qtbot.addWidget(w)
    return w


def _select_line(widget, block_no) -> None:
    from qtpy.QtGui import QTextCursor

    cursor = QTextCursor(widget.editor.document().findBlockByNumber(block_no))
    widget.editor.setTextCursor(cursor)


# ----------------------------------------------------------------- binding


def test_set_shelxfile_populates_editor_text(widget, document):
    assert widget.editor.toPlainText() == document.text
    assert widget.editor.document().blockCount() == document.line_count


def test_accepts_a_bare_shelxfile_for_backwards_compatibility(qtbot, shx):
    w = ShelxEditorWidget(shx)
    qtbot.addWidget(w)
    assert w.shelxfile is shx
    assert isinstance(w.document, ShelxDocument)
    assert w.editor.toPlainText() == shx.dumps()


def test_document_and_shelxfile_agree(widget, document):
    assert widget.document is document
    assert widget.shelxfile is document.shelxfile


def test_clear_unbinds_the_document(widget, document):
    widget.clear()
    assert widget.document is None
    assert widget.editor.toPlainText() == ''
    assert widget.editor.isReadOnly()
    assert not widget.is_dirty
    assert all(not button.isEnabled() for button in widget.toolbar.buttons)

    # The view must no longer follow the document it was unbound from.
    document.add_restraint('SADI 0.02 C1 C2')
    assert widget.editor.toPlainText() == ''


def test_binding_again_after_clear_works(widget, document):
    widget.clear()
    widget.set_document(document)
    assert widget.editor.toPlainText() == document.text
    assert not widget.editor.isReadOnly()
    assert all(button.isEnabled() for button in widget.toolbar.buttons)


def test_an_unbound_editor_is_disabled(qtbot):
    w = ShelxEditorWidget()
    qtbot.addWidget(w)
    assert w.document is None
    assert w.editor.isReadOnly()
    assert all(not button.isEnabled() for button in w.toolbar.buttons)


# --------------------------------------------------------------- toolbar


def test_toolbar_is_a_widget_of_its_own(widget):
    """So a host can place it outside the 80-column-wide text area."""
    assert isinstance(widget.toolbar, ShelxEditorToolbar)
    assert widget.toolbar.parent() is widget
    assert widget.apply_button is widget.toolbar.apply_button


def test_toolbar_buttons_still_work_after_reparenting(qtbot, widget):
    host = QWidget()
    qtbot.addWidget(host)
    QVBoxLayout(host).addWidget(widget.toolbar)
    assert widget.toolbar.parent() is host

    widget.editor.setPlainText(widget.editor.toPlainText() + '\nREM from the toolbar\n')
    widget.apply_button.click()
    assert 'REM from the toolbar' in widget.document.text


def test_character_width_covers_84_columns(widget):
    from qtpy.QtGui import QFontMetricsF

    width = widget.character_width()
    text = QFontMetricsF(widget.editor.font()).horizontalAdvance('0' * 84)
    # The frame, document margins and scrollbar come on top of the glyphs,
    # but the toolbar's much larger width must not.
    assert width > text
    assert width < text + 120
    assert widget.character_width(40) < width


# ------------------------------------------------------------- navigation


def test_jump_to_atom_moves_cursor_and_highlights(widget, document, shx):
    atom = shx.atoms.all_atoms[0]
    assert widget.jump_to_atom(atom.fullname_short) is True
    block_no = widget.editor.textCursor().blockNumber()
    assert block_no == document.line_of(atom)
    assert len(widget.editor.extraSelections()) == 1


def test_jump_to_atom_unknown_name_returns_false(widget):
    assert widget.jump_to_atom('DOES_NOT_EXIST_1') is False


def test_atom_selected_emitted_on_cursor_move(qtbot, widget, document, shx):
    atom = shx.atoms.all_atoms[2]
    with qtbot.waitSignal(widget.atom_selected, timeout=1000) as blocker:
        _select_line(widget, document.line_of(atom))
    assert blocker.args == [atom.fullname_short]


def test_atom_selected_not_emitted_during_jump(widget, shx):
    atom = shx.atoms.all_atoms[3]
    received = []
    widget.atom_selected.connect(received.append)
    widget.jump_to_atom(atom.fullname_short)
    assert received == []


# ---------------------------------------------------------------- editing


def test_delete_selected_atoms_updates_model(widget, document, shx):
    n_before = len(shx.atoms)
    atom = shx.atoms.all_atoms[0]
    _select_line(widget, document.line_of(atom))

    assert widget.delete_selected_atoms() is True
    assert len(shx.atoms) == n_before - 1
    assert document.line_of(atom) is None


def test_delete_selected_atoms_refreshes_the_view(widget, document, shx):
    atom = shx.atoms.all_atoms[0]
    _select_line(widget, document.line_of(atom))
    widget.delete_selected_atoms()
    assert widget.editor.toPlainText() == document.text


def test_delete_selected_atoms_blocked_while_dirty(widget, shx):
    widget.editor.insertPlainText(' ')  # hand-edit -> dirty
    assert widget.is_dirty is True
    n_before = len(shx.atoms)
    assert widget.delete_selected_atoms() is False
    assert len(shx.atoms) == n_before
    assert not widget.error_label.isHidden()


def test_column_mode_inserts_at_each_line_and_pads_short_lines(qtbot, widget):
    from qtpy.QtGui import QTextCursor

    widget.editor.setPlainText('abc\nx')
    cursor = QTextCursor(widget.editor.document().findBlockByNumber(0))
    cursor.setPosition(cursor.position() + 2)
    widget.editor.setTextCursor(cursor)

    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )
    assert widget.editor.column_mode
    assert not widget.column_mode_label.isHidden()
    qtbot.keyClicks(widget.editor, 'Q')

    assert widget.editor.toPlainText() == 'abQc\nx Q'
    assert widget.is_dirty


def test_column_mode_delete_and_backspace_apply_to_all_lines(qtbot, widget):
    from qtpy.QtGui import QTextCursor

    widget.editor.setPlainText('abcd\nxyzw\npq')
    cursor = QTextCursor(widget.editor.document().findBlockByNumber(0))
    cursor.setPosition(cursor.position() + 2)
    widget.editor.setTextCursor(cursor)
    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )

    qtbot.keyClick(widget.editor, Qt.Key.Key_Delete)
    assert widget.editor.toPlainText() == 'abd\nxyw\npq'
    qtbot.keyClick(widget.editor, Qt.Key.Key_Backspace)
    assert widget.editor.toPlainText() == 'ad\nxw\np'


def test_column_mode_respects_read_only(qtbot, widget):
    from qtpy.QtGui import QTextCursor

    widget.editor.setPlainText('abcd\nxyzw')
    cursor = QTextCursor(widget.editor.document().findBlockByNumber(0))
    cursor.setPosition(cursor.position() + 2)
    widget.editor.setTextCursor(cursor)
    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )
    widget.editor.setReadOnly(True)

    qtbot.keyClicks(widget.editor, 'Q')
    qtbot.keyClick(widget.editor, Qt.Key.Key_Delete)
    qtbot.keyClick(widget.editor, Qt.Key.Key_Backspace)

    assert widget.editor.toPlainText() == 'abcd\nxyzw'


def test_column_mode_horizontal_movement_and_edit_are_one_undo_step(qtbot, widget):
    from qtpy.QtGui import QTextCursor

    widget.editor.setPlainText('ab\nx')
    cursor = QTextCursor(widget.editor.document().findBlockByNumber(0))
    widget.editor.setTextCursor(cursor)
    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )

    qtbot.keyClick(widget.editor, Qt.Key.Key_Right)
    assert widget.editor.column == 1
    qtbot.keyClicks(widget.editor, '!')
    assert widget.editor.toPlainText() == 'a!b\nx!'

    widget.editor.undo()
    assert widget.editor.toPlainText() == 'ab\nx'

    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )
    assert not widget.editor.column_mode
    assert widget.column_mode_label.isHidden()


def test_column_mode_end_moves_carets_to_each_line_end_before_trailing_spaces(qtbot, widget):
    from qtpy.QtGui import QTextCursor

    widget.editor.setPlainText('alpha  \nbeta \nx')
    cursor = QTextCursor(widget.editor.document().findBlockByNumber(0))
    cursor.setPosition(cursor.position() + 1)
    widget.editor.setTextCursor(cursor)
    qtbot.keyClick(
        widget.editor,
        Qt.Key.Key_Insert,
        Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.ShiftModifier,
    )

    qtbot.keyClick(widget.editor, Qt.Key.Key_End)
    assert widget.editor.column == 5
    qtbot.keyClicks(widget.editor, '!')
    assert widget.editor.toPlainText() == 'alpha!  \nbeta! \nx!'

    qtbot.keyClick(widget.editor, Qt.Key.Key_Home)
    assert widget.editor.column == 0
    qtbot.keyClicks(widget.editor, '$')
    assert widget.editor.toPlainText() == '$alpha!  \n$beta! \n$x!'


def test_add_and_delete_restraint_updates_model(widget, document, shx):
    n_before = len(shx.restraints._restraints)
    report = document.add_restraint('SADI 0.02 C1 C2')
    restraint = report.added[0]
    assert len(shx.restraints._restraints) == n_before + 1
    assert widget.editor.toPlainText() == document.text  # observer refreshed it

    _select_line(widget, document.line_of(restraint))
    assert widget.delete_selected_restraint() is True
    assert len(shx.restraints._restraints) == n_before


def test_deleting_a_restraint_keeps_its_atoms(widget, document, shx):
    """D-9: card removal is never a statement about the atoms it named."""
    report = document.add_restraint('SADI 0.02 C1 C2')
    restraint = report.added[0]
    n_atoms = len(shx.atoms)

    _select_line(widget, document.line_of(restraint))
    widget.delete_selected_restraint()
    assert len(shx.atoms) == n_atoms


def test_model_changed_emitted_on_delete(qtbot, widget, document, shx):
    atom = shx.atoms.all_atoms[0]
    _select_line(widget, document.line_of(atom))
    with qtbot.waitSignal(widget.model_changed, timeout=1000) as blocker:
        widget.delete_selected_atoms()
    assert blocker.args == [shx]


# ------------------------------------------------------------------ apply


def test_apply_keeps_the_document_and_its_history(widget):
    """``apply`` swaps the *model*, in place, and keeps everything around it."""
    old_document = widget.document
    assert widget.apply() is True
    assert widget.document is old_document
    assert isinstance(widget.document, ShelxDocument)
    assert isinstance(widget.shelxfile, Shelxfile)


def test_apply_does_not_bury_an_earlier_edit(widget):
    """A step made before ``apply`` must still be reachable by undo."""
    widget.document.add_restraint('SADI 0.02 C1 C2')
    assert widget.document.history.undo_label == 'Add restraint'

    widget.editor.setPlainText(widget.editor.toPlainText() + '\nREM applied\n')
    assert widget.apply() is True
    assert widget.document.history.undo_label == 'Edit text'

    assert widget.document.undo().label == 'Edit text'
    assert widget.document.undo().label == 'Add restraint'
    assert 'SADI 0.02 C1 C2' not in widget.document.text


def test_apply_keeps_the_observer_bound(widget):
    """The view keeps following the document it was bound to."""
    document = widget.document
    widget.apply()
    document.add_restraint('SADI 0.02 C1 C2')
    assert widget.editor.toPlainText() == document.text


def test_apply_normalises_the_text_by_default(widget):
    widget.editor.setPlainText(widget.editor.toPlainText() + '\nREM normalise me\n')
    assert widget.apply() is True
    assert widget.editor.toPlainText() == widget.document.text


def test_apply_can_leave_the_text_alone(widget):
    """A live editor must not have its own input reformatted under the cursor."""
    typed = widget.editor.toPlainText() + '\nREM   kept    as-is\n'
    widget.editor.setPlainText(typed)
    assert widget.apply(normalise=False) is True
    assert widget.editor.toPlainText() == typed
    assert 'kept    as-is' in widget.editor.toPlainText()
    assert not widget.is_dirty


def test_coalescing_applies_fold_into_one_undo_step(widget):
    base = widget.editor.toPlainText()
    for n in range(3):
        widget.editor.setPlainText(f'{base}\nREM burst {n}\n')
        assert widget.apply(normalise=False, coalesce=True) is True

    assert widget.document.history.undo_labels.count('Edit text') == 1
    widget.document.undo()
    assert 'REM burst' not in widget.document.text


def test_apply_on_broken_text_keeps_old_model(widget):
    old_document = widget.document
    old_text = old_document.text
    widget.editor.setPlainText('this is not a shelx file at all')
    assert widget.apply() is False
    assert widget.document is old_document
    assert widget.document.text == old_text
    assert not widget.error_label.isHidden()


def test_parse_error_signal_carries_a_line_number(qtbot, widget):
    widget.editor.setPlainText('this is not a shelx file at all')
    with qtbot.waitSignal(widget.parse_error, timeout=1000) as blocker:
        widget.apply()
    message, line = blocker.args
    assert message
    assert isinstance(line, int)


# --------------------------------------------------------------- refine


def test_refine_without_a_file_path_shows_an_error(qtbot):
    """No ``resfile`` -> a clear inline error, no attempt to run SHELXL."""
    document = ShelxDocument.from_string(Path(RESOURCE).read_text())
    w = ShelxEditorWidget(document)
    qtbot.addWidget(w)
    assert w.refine() is False
    assert not w.error_label.isHidden()


def test_refine_applies_pending_text_edits_first(qtbot, widget):
    """A dirty editor should be committed, exactly like clicking Apply."""
    widget.editor.setPlainText('this is not a shelx file at all')
    assert widget.refine() is False
    assert not widget.error_label.isHidden()


@pytest.fixture
def refine_widget(qtbot, tmp_path):
    from shelxfile.refine.refine import find_shelxl_exe

    if not find_shelxl_exe():
        pytest.skip('SHELXL not found')
    resource_dir = Path('tests/resources/model_finished')
    shutil.copy(resource_dir / 'p21c.res', tmp_path)
    shutil.copy(resource_dir / 'p21c.hkl', tmp_path)
    w = ShelxEditorWidget(ShelxDocument.from_file(tmp_path / 'p21c.res'))
    qtbot.addWidget(w)
    return w


def _refine_and_wait(qtbot, widget, **kwargs) -> tuple[bool, str]:
    with qtbot.waitSignal(widget.refine_finished, timeout=60000) as blocker:
        assert widget.refine(**kwargs) is True
    return tuple(blocker.args)


def test_refine_button_loads_the_refined_result(qtbot, refine_widget):
    old_shx = refine_widget.shelxfile
    assert _refine_and_wait(qtbot, refine_widget, cycles=1) == (True, '')
    assert refine_widget.shelxfile is not old_shx
    assert refine_widget.editor.toPlainText() == refine_widget.document.text
    assert 'L.S. 1' in refine_widget.editor.toPlainText()


@pytest.mark.parametrize('anis', [False, True], ids=['plain-click', 'ctrl-click'])
def test_refine_button_only_adds_anis_for_ctrl_click(qtbot, refine_widget, tmp_path, anis):
    document = refine_widget.document
    atom = document.shelxfile.atoms.get_atom_by_name('GA1')
    assert atom is not None
    document.set_uvals([(atom, [atom.ueq])])
    before = document.text
    modifier = Qt.KeyboardModifier.ControlModifier if anis else Qt.KeyboardModifier.NoModifier

    with qtbot.waitSignal(refine_widget.refine_finished, timeout=60000) as blocker:
        qtbot.mouseClick(refine_widget.refine_button, Qt.MouseButton.LeftButton, modifier)
        assert document.text == before

    assert tuple(blocker.args) == (True, '')
    assert ('ANIS' in (tmp_path / 'p21c.ins').read_text().splitlines()) is anis
    atoms = document.shelxfile.atoms
    atom = atoms.get_atom_by_name('GA1')
    assert atom is not None and atom.is_anisotropic is anis
    if anis:
        assert all(atom.is_anisotropic for atom in atoms if not (atom.is_hydrogen or atom.qpeak))
    assert atoms.hydrogen_atoms and all(atom.is_isotropic for atom in atoms.hydrogen_atoms)
    assert document.undo().label == 'Refine (SHELXL)'
    assert document.text == before


@pytest.mark.skipif(sys.platform != 'darwin', reason='Cocoa maps physical Ctrl-click to a context menu')
def test_macos_ctrl_click_refines_anisotropically(qtbot, widget, monkeypatch):
    refinements = []
    monkeypatch.setattr(widget, 'refine', lambda *, anis: refinements.append(anis))
    with qtbot.waitExposed(widget):
        widget.show()
    button = widget.refine_button
    pos = button.mapTo(widget, button.rect().center())
    for modifier in (Qt.KeyboardModifier.NoModifier, Qt.KeyboardModifier.MetaModifier):
        qtbot.mouseClick(widget.windowHandle(), Qt.MouseButton.RightButton, modifier, pos)
    assert refinements == [True]


def test_refine_does_not_block(qtbot, refine_widget):
    """refine() returns while SHELXL still runs; the text is locked meanwhile."""
    old_shx = refine_widget.shelxfile
    with qtbot.waitSignal(refine_widget.refine_finished, timeout=60000):
        assert refine_widget.refine(cycles=1) is True
        assert refine_widget.is_refining
        assert refine_widget.shelxfile is old_shx
        assert refine_widget.editor.isReadOnly()
        assert not refine_widget.refine_button.isEnabled()
        assert refine_widget.refine() is False  # one at a time
    assert not refine_widget.is_refining
    assert not refine_widget.editor.isReadOnly()
    assert refine_widget.refine_button.isEnabled()


def test_refine_emits_model_changed(qtbot, refine_widget):
    with qtbot.waitSignal(refine_widget.model_changed, timeout=60000):
        refine_widget.refine(cycles=1)


def test_refine_reports_its_progress(qtbot, refine_widget):
    events: list[tuple] = []
    refine_widget.refine_started.connect(lambda: events.append(('started',)))
    refine_widget.refine_output.connect(lambda line: events.append(('output', line)))
    refine_widget.refine_finished.connect(lambda ok, msg: events.append(('finished', ok, msg)))
    _refine_and_wait(qtbot, refine_widget, cycles=1)
    assert events[0] == ('started',)
    assert events[-1] == ('finished', True, '')
    output = [event[1] for event in events[1:-1]]
    assert output and all(event[0] == 'output' for event in events[1:-1])
    assert 'R1' in ''.join(output)


def test_binding_another_document_abandons_the_refinement(qtbot, refine_widget, document):
    finished: list[tuple[bool, str]] = []
    refine_widget.refine_finished.connect(lambda ok, msg: finished.append((ok, msg)))
    job_document = refine_widget.document
    assert refine_widget.refine(cycles=1) is True
    job = refine_widget._refine_job
    refine_widget.set_document(document)
    assert finished and finished[0][0] is False
    assert not refine_widget.is_refining
    # The late result is ignored, not adopted into either document.
    job_text = job_document.text
    qtbot.waitUntil(lambda: job.done, timeout=60000)
    qtbot.wait(200)  # let the queued completion arrive
    assert job.result is not None
    assert job_document.text == job_text
    assert refine_widget.document is document
    assert len(finished) == 1

def test_a_failed_refine_reports_why(qtbot):
    document = ShelxDocument.from_string(Path(RESOURCE).read_text())
    w = ShelxEditorWidget(document)
    qtbot.addWidget(w)
    finished: list[tuple[bool, str]] = []
    w.refine_finished.connect(lambda ok, msg: finished.append((ok, msg)))
    assert w.refine() is False
    assert len(finished) == 1
    ok, message = finished[0]
    assert ok is False and 'no file path' in message


# ------------------------------------------------------ free variable hover


def _line_and_column(widget, line_start: str, token: str) -> tuple[int, int]:
    """Line starting with *line_start* and the column of *token* on it."""
    for number, text in enumerate(widget.text().splitlines()):
        if text.startswith(line_start) and token in text:
            return number, text.index(token) + 1
    raise AssertionError(f'no line starts with {line_start!r}')


def _edited_widget(qtbot, replacements: dict[str, str]) -> ShelxEditorWidget:
    text = Path(RESOURCE).read_text()
    for old, new in replacements.items():
        assert old in text
        text = text.replace(old, new, 1)
    w = ShelxEditorWidget(ShelxDocument.from_string(text))
    qtbot.addWidget(w)
    return w


def test_free_variable_tooltip_on_an_atom_sof(widget):
    line, column = _line_and_column(widget, 'O1 ', '-31.00000')
    assert widget.free_variable_tooltip(line, column) == (
        '<p style="white-space:pre">Free variable 3 = 0.558<br>'
        '-31.000 = 1 \u00d7 (1 \u2212 fv(3)) = <b>0.442</b></p>')


def test_free_variable_tooltip_never_wraps(widget):
    from qtpy.QtGui import QTextDocument

    line, column = _line_and_column(widget, 'O1 ', '-31.00000')
    document = QTextDocument()
    document.setHtml(widget.free_variable_tooltip(line, column))
    document.setTextWidth(20)
    document.size()  # lays the document out
    assert document.firstBlock().layout().lineCount() == 2  # just the <br>


def test_free_variable_tooltip_on_part_sof(widget):
    line, column = _line_and_column(widget, 'PART 2 -31', '-31')
    assert 'Free variable 3 = 0.558<br>' in widget.free_variable_tooltip(line, column)


def test_free_variable_tooltip_ignores_plain_numbers(widget):
    line, column = _line_and_column(widget, 'O1 ', '0.074835')
    assert widget.free_variable_tooltip(line, column) is None
    line, column = _line_and_column(widget, 'O1 ', '3 ')
    assert widget.free_variable_tooltip(line, column) is None  # SFAC number
    line, column = _line_and_column(widget, 'SADI_CCF3 0.02', '0.02')
    assert widget.free_variable_tooltip(line, column) is None


def test_free_variable_tooltip_names_fvar_entries(widget):
    line, column = _line_and_column(widget, 'FVAR', '0.08684')
    assert widget.free_variable_tooltip(line, column) == 'Overall scale factor (osf)'
    line, column = _line_and_column(widget, 'FVAR', '0.48096')
    assert widget.free_variable_tooltip(line, column) == 'Free variable 2'


def test_free_variable_tooltip_on_dfix_distance(qtbot):
    w = _edited_widget(qtbot, {'DFIX_CCF3 1.44 0.02': 'DFIX_CCF3 20.5 0.02'})
    line, column = _line_and_column(w, 'DFIX_CCF3', '20.5')
    assert w.free_variable_tooltip(line, column) == (
        '<p style="white-space:pre">Free variable 2 = 0.481<br>'
        '20.500 = 0.5 \u00d7 fv(2) = <b>0.240</b></p>')
    assert w.free_variable_tooltip(line, column + 5) is None  # the esd


@pytest.mark.parametrize(('card', 'token', 'formula'), [
    ('DFIX_CCF3 19.5 0.02 O1 C1', '19.5', '-0.5 \u00d7 fv(2) = <b>-0.240</b>'),
    ('DFIX_CCF3 -24 0.02 O1 C1', '-24', '4 \u00d7 fv(2) = <b>1.924</b>'),
    ('DANG_CCF3 -24 0.02 O1 C1', '-24', '4 \u00d7 fv(2) = <b>1.924</b>'),
    ('CHIV_CCF3 -19.5 0.02 O1', '-19.5', '-0.5 \u00d7 (1 \u2212 fv(2)) = <b>-0.260</b>'),
])
def test_free_variable_tooltip_uses_shelxl_signed_factors(qtbot, card, token, formula):
    w = _edited_widget(qtbot, {'DFIX_CCF3 1.44 0.02 O1 C1': card})
    line, column = _line_and_column(w, card[:4], token)
    tooltip = w.free_variable_tooltip(line, column)
    assert tooltip is not None and formula in tooltip


def test_free_variable_tooltip_on_direct_indices_but_not_literal_sigmas(qtbot):
    w = _edited_widget(qtbot, {
        'L.S. 10': 'L.S. 10\nABIN 2 9\nBASF 0.15\nEXTI 0\nSUMP 1 0.01 30.04 3 0.5 4 0.8 5',
        'SADI_CCF3 0.04 O1 C2 O1 C3 O1 C4': 'SADI_CCF3 30.04 O1 C2 O1 C3 O1 C4',
    })
    line, column = _line_and_column(w, 'ABIN', ' 2')
    assert w.free_variable_tooltip(line, column) == 'Free variable 2 = 0.481'
    line, column = _line_and_column(w, 'ABIN', ' 9')
    assert w.free_variable_tooltip(line, column) == 'Free variable 9 is not defined on FVAR'
    line, column = _line_and_column(w, 'SUMP', ' 3 ')
    assert w.free_variable_tooltip(line, column) == 'Free variable 3 = 0.558'
    line, column = _line_and_column(w, 'SUMP', ' 4 ')
    assert w.free_variable_tooltip(line, column) == 'Refinement parameter 4 (BASF 1)'
    line, column = _line_and_column(w, 'SUMP', ' 5')
    assert w.free_variable_tooltip(line, column) == 'Refinement parameter 5 (EXTI)'
    for keyword in ('SUMP', 'SADI_CCF3 30.04'):
        line, column = _line_and_column(w, keyword, '30.04')
        assert w.free_variable_tooltip(line, column) is None


@pytest.mark.parametrize(('card', 'keyword'), [
    ('BEDE O1 C1 1.5 30.04 0.1 0.2', 'BEDE'),
    ('LONE O1 2 30.04 0.1 0.2 1.5', 'LONE'),
])
def test_free_variable_tooltip_on_electron_density_parameters(qtbot, card, keyword):
    w = _edited_widget(qtbot, {'L.S. 10': f'L.S. 10\n{card}'})
    line, column = _line_and_column(w, keyword, '30.04')
    assert w.free_variable_tooltip(line, column) == (
        '<p style="white-space:pre">Free variable 3 = 0.558<br>'
        '30.040 = 0.04 \u00d7 fv(3) = <b>0.022</b></p>')


def test_free_variable_tooltip_on_a_continued_u_value(qtbot):
    w = _edited_widget(qtbot, {'0.01852   -0.00468': '21.00000   -0.00468'})
    line, column = _line_and_column(w, ' ', '21.00000')
    assert 'Free variable 2 = 0.481<br>' in w.free_variable_tooltip(line, column)


def test_free_variable_tooltip_on_afix_sof_and_u(qtbot):
    w = _edited_widget(qtbot, {'AFIX  43\n': 'AFIX  43 0.93 21 -31\n'})
    line, column = _line_and_column(w, 'AFIX', '21')
    assert 'Free variable 2 = 0.481<br>21.000 = 1 \u00d7 fv(2)' in w.free_variable_tooltip(line, column)
    line, column = _line_and_column(w, 'AFIX', '-31')
    assert 'Free variable 3 = 0.558<br>' in w.free_variable_tooltip(line, column)
    line, column = _line_and_column(w, 'AFIX', '0.93')
    assert w.free_variable_tooltip(line, column) is None  # d takes no code


def test_free_variable_tooltip_reports_an_undefined_variable(qtbot):
    w = _edited_widget(qtbot, {'PART 2 -31': 'PART 2 -91'})
    line, column = _line_and_column(w, 'PART 2 -91', '-91')
    assert w.free_variable_tooltip(line, column) == 'Free variable 9 is not defined on FVAR'


def test_free_variable_tooltip_waits_for_applied_text(widget):
    line, column = _line_and_column(widget, 'O1 ', '-31.00000')
    widget.editor.insertPlainText(' ')
    assert widget.is_dirty
    assert widget.free_variable_tooltip(line, column) is None


def test_hovering_a_free_variable_code_shows_a_tooltip(widget, monkeypatch):
    from qtpy.QtCore import QEvent, QPoint
    from qtpy.QtGui import QHelpEvent, QTextCursor
    from qtpy.QtWidgets import QToolTip

    widget.resize(900, 700)
    widget.show()
    line, column = _line_and_column(widget, 'O1 ', '-31.00000')
    block = widget.editor.document().findBlockByNumber(line)
    cursor = QTextCursor(block)
    cursor.setPosition(block.position() + column)
    widget.editor.setTextCursor(cursor)
    widget.editor.ensureCursorVisible()
    pos = widget.editor.cursorRect(cursor).center()
    shown: list[str] = []
    monkeypatch.setattr(QToolTip, 'showText', lambda _pos, text, *args: shown.append(text))
    viewport = widget.editor.viewport()
    event = QHelpEvent(QEvent.Type.ToolTip, pos, viewport.mapToGlobal(pos))
    assert widget.eventFilter(viewport, event) is True
    assert shown and 'Free variable 3 = 0.558<br>' in shown[0]

    shown.clear()
    far_right = QPoint(viewport.width() - 2, pos.y())
    widget.eventFilter(viewport, QHelpEvent(QEvent.Type.ToolTip, far_right, viewport.mapToGlobal(far_right)))
    assert not shown

# ---------------------------------------------------------------- dialogs


def test_add_atom_dialog_values(qtbot, document):
    dialog = AddAtomDialog(document)
    qtbot.addWidget(dialog)
    dialog.name_edit.setText('C999')
    dialog.x_edit.setValue(0.1)
    dialog.y_edit.setValue(0.2)
    dialog.z_edit.setValue(0.3)
    values = dialog.values()
    assert values['name'] == 'C999'
    assert values['coordinates'] == [0.1, 0.2, 0.3]
    n_before = len(document.shelxfile.atoms)
    document.add_atom(**values)
    assert len(document.shelxfile.atoms) == n_before + 1


def test_add_atom_dialog_proposes_a_free_name(qtbot, document):
    dialog = AddAtomDialog(document)
    qtbot.addWidget(dialog)
    proposed = dialog.name_edit.text()
    assert proposed
    assert document.shelxfile.atoms.get_atom_by_name(proposed) is None


def test_add_restraint_dialog_instruction_line(qtbot):
    dialog = AddRestraintDialog()
    qtbot.addWidget(dialog)
    idx = dialog.keyword_combo.findText('SADI')
    dialog.keyword_combo.setCurrentIndex(idx)
    dialog.params_edit.setText('0.02 C1 C2')
    assert dialog.instruction_line() == 'SADI 0.02 C1 C2'


def test_add_restraint_dialog_offers_the_documented_vocabulary(qtbot):
    from shelxfile.edit import restraint_keywords

    dialog = AddRestraintDialog()
    qtbot.addWidget(dialog)
    offered = [dialog.keyword_combo.itemText(i) for i in range(dialog.keyword_combo.count())]
    assert offered == restraint_keywords()
