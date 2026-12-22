import shutil
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import MagicMock, patch

from shelxfile import Shelxfile
from shelxfile.refine.refine import get_xl_version_string, find_shelxl_exe


def clean_refine_files(basename='p21c'):
    Path('{}.res'.format(basename)).unlink(missing_ok=True)
    Path('{}.ins'.format(basename)).unlink(missing_ok=True)
    Path('{}.lst'.format(basename)).unlink(missing_ok=True)
    Path('{}.fcf'.format(basename)).unlink(missing_ok=True)
    Path('{}.fcf6'.format(basename)).unlink(missing_ok=True)
    Path('{}.cif'.format(basename)).unlink(missing_ok=True)
    Path('{}.hkl'.format(basename)).unlink(missing_ok=True)


class TestRefine(TestCase):
    def setUp(self) -> None:
        if not find_shelxl_exe():
            self.skipTest('SHELXL not found')
        res = Path('tests/resources/complete_run/p21c.res')
        shutil.copy(res, '.')
        self.shx = Shelxfile(debug=True)
        self.shx.read_file('./p21c.res')

    def tearDown(self) -> None:
        clean_refine_files('p21c')

    def test_get_xl_version_string_with_no_path(self):
        self.assertEqual('', get_xl_version_string(''))

    def test_get_xl_version_string_with_real_path(self):
        shx = which('shelxl') if which('shelxl') else which('xl')
        self.assertTrue(get_xl_version_string(shx) in ('2019/2', '2018/3', '2019/1', '2019/3', ''))

    def test_check_cycle_numbers(self):
        self.assertEqual('L.S. 10', str(self.shx.cycles))

    def test_set_cycle_numbers_directly(self):
        self.shx.cycles.number = 3
        self.assertEqual('L.S. 3', str(self.shx.cycles))

    def test_set_cycle_numbers_by_set_function(self):
        self.shx.cycles.set_refine_cycles(4)
        self.assertEqual('L.S. 4', str(self.shx.cycles))
        self.assertEqual('L.S. 4', self.shx._reslist[self.shx.cycles.index].__repr__())

    def test_set_cycle_numbers_negative(self):
        self.shx.cycles.set_refine_cycles(-1)
        self.assertEqual('L.S. -1', str(self.shx.cycles))

    def test_set_cycle_numbers_directly2(self):
        self.shx.cycles.cycles = 3
        self.assertEqual('L.S. 10', str(self.shx.cycles))


class TestWeightConvergenceWithoutRefinement(TestCase):
    """These cases never reach SHELXL, so they run without it."""

    def test_nothing_loaded(self):
        self.assertFalse(Shelxfile().refine_weight_convergence())

    def test_no_suggested_weight(self):
        shx = Shelxfile()
        shx.read_string('WGHT 0.1 0\nHKLF 4\nEND\n')
        self.assertFalse(shx.refine_weight_convergence())

    def test_refinement_not_possible(self):
        shx = Shelxfile()
        shx.read_string('WGHT 0.1 0\nHKLF 4\nEND\nWGHT 0.2 1\n')
        self.assertFalse(shx.refine_weight_convergence())


class TestRefineInTemporaryDirectory(TestCase):
    """SHELXL is faked, so these run without it."""

    def setUp(self) -> None:
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name).resolve() / 'a_very_long_structure_directory_name'
        self.directory.mkdir()
        self.res = self.directory / 'structure.res'
        self.res.write_text('L.S. 4\n+../frag.dfx\nHKLF 4\nEND\n')
        self.res.with_suffix('.hkl').touch()
        (self.directory.parent / 'frag.dfx').write_text('REM fragment\n')
        self.shx = Shelxfile()
        self.shx.read_file(self.res)

    def refine_with_fake_shelxl(self, returncode: int) -> None:
        def fake_popen(command, cwd, **_):
            self.work_directory = cwd
            self.name = name = command[-1]
            self.assertTrue((cwd / f'{name}.ins').is_file())
            self.assertTrue((cwd / f'{name}.hkl').is_file())
            self.assertTrue((cwd / '../frag.dfx').is_file())
            (cwd / f'{name}.res').write_text('REM refined\nHKLF 4\nEND\n')
            (cwd / f'{name}.lst').write_text('listing\n' * 10)
            process = MagicMock(returncode=returncode, stdout=[])
            process.__enter__.return_value = process
            return process

        with patch('shelxfile.refine.refine.find_shelxl_exe', return_value='shelxl'), \
                patch('shelxfile.refine.refine.subprocess.Popen', side_effect=fake_popen):
            self.shx.refine()

    def test_results_are_copied_back_under_the_original_name(self):
        self.refine_with_fake_shelxl(returncode=0)
        self.assertEqual('structure', self.name)
        self.assertIn('REM refined', self.res.read_text())
        self.assertTrue(self.res.with_suffix('.lst').is_file())
        self.assertTrue(self.res.with_suffix('.ins').is_file())
        self.assertTrue(self.res.with_suffix('.shx-bak').is_file())
        self.assertFalse(self.work_directory.exists())

    def test_too_long_name_is_truncated_for_shelxl_only(self):
        # 101 bytes, and the limit of 76 falls into the middle of an "ö".
        long_res = self.res.with_name('-a' + 'ö' * 50 + '.res')
        self.res.rename(long_res)
        self.res.with_suffix('.hkl').rename(long_res.with_suffix('.hkl'))
        self.res = long_res
        self.shx.read_file(self.res)
        self.refine_with_fake_shelxl(returncode=0)
        self.assertEqual('a' + 'ö' * 37, self.name)
        self.assertIn('REM refined', self.res.read_text())

    def test_failed_refinement_keeps_the_res_file(self):
        before = self.res.read_text()
        with self.assertRaises(SystemExit):
            self.refine_with_fake_shelxl(returncode=1)
        self.assertEqual(before, self.res.read_text())
        self.assertTrue(self.res.with_suffix('.lst').is_file())


class TestRefineFinishedmodel(TestCase):

    def setUp(self) -> None:
        if not find_shelxl_exe():
            self.skipTest('SHELXL not found')
        res = Path('tests/resources/model_finished/p21c.res')
        hkl = Path('tests/resources/model_finished/p21c.hkl')
        shutil.copy(res, '.')
        shutil.copy(hkl, '.')
        self.shx = Shelxfile(debug=True)
        self.shx.read_file('./p21c.res')

    def tearDown(self) -> None:
        clean_refine_files('p21c')
        # pass

    def test_refine_with_cycle_number_set_to_4_in_LScycles(self):
        self.assertTrue('L.S. 10' in Path('p21c.res').read_text())
        self.shx.cycles.set_refine_cycles(2)
        self.shx.refine(backup_before=False)
        txt = Path('p21c.res').read_text()
        self.assertTrue('L.S. 2' in txt)

    def test_refine_with_cycle_number_set_to_4_in_refine(self):
        self.assertTrue('L.S. 10' in Path('p21c.res').read_text())
        self.shx.refine(2, backup_before=False)
        txt = Path('p21c.res').read_text()
        self.assertTrue('L.S. 2' in txt)

    def test_refine_with_ANIS_inserted_and_cycle_number_set_to_4_in_refine(self):
        self.assertFalse('ANIS' in Path('p21c.res').read_text())
        self.shx.insert_anis()
        self.shx.refine(3, backup_before=False)
        self.assertTrue('ANIS' in Path('p21c.ins').read_text())
        self.assertFalse('ANIS' in Path('p21c.res').read_text())

    def test_refine_with_ANIS_inserted_for_one_atom(self):
        a = self.shx.atoms.get_atom_by_name('C1_3')
        self.assertEqual(True, a.is_isotropic)
        self.shx.insert_anis(atoms='C1_3')
        self.shx.refine(1, backup_before=False)
        a = self.shx.atoms.get_atom_by_name('C1_3')
        self.assertEqual(False, a.is_isotropic)

    def test_refine_with_cycle_number_set_to_0_in_refine(self):
        self.assertTrue('L.S. 10' in Path('p21c.res').read_text())
        self.refine = self.shx.refine(0, backup_before=False)
        txt = Path('p21c.res').read_text()
        self.assertTrue('L.S. 0' in txt)


if __name__ == '__main__':
    print('foo')
