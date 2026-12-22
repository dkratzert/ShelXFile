# ----------------------------------------------------------------------------
# "THE BEER-WARE LICENSE" (Revision 42):
# <dkratzert@gmx.de> wrote this file. As long as you retain
# this notice you can do whatever you want with this stuff. If we meet some day,
# and you think this stuff is worth it, you can buy me a beer in return.
# Daniel Kratzert
# ----------------------------------------------------------------------------
#
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from shutil import copyfile, which
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Callable

    from shelxfile import Shelxfile
from shelxfile.misc.misc import find_line, sep_line
from shelxfile.shelx.cards import ACTA

#: Longest file name (without ending, in bytes) SHELXL can handle. With longer
#: names it cuts off the file endings.
_MAX_NAME_LENGTH = 76


def _shelxl_name(stem: str) -> str:
    """The name SHELXL runs on: *stem*, shortened as far as SHELXL needs it."""
    # A leading dash would make SHELXL read the name as an option.
    encoded = os.fsencode(stem.lstrip('-'))[:_MAX_NAME_LENGTH]
    # 'ignore' drops a multibyte character that was cut in half.
    return encoded.decode(sys.getfilesystemencoding(), errors='ignore') or 'shx'


def get_xl_version_string(exe: str) -> str:
    """
    Extracts the version string from a SHELXL executable.
    This is fast and needs no hashes etc.
    :type exe: str
    :param exe: path to SHELXL executable
    """
    try:
        with open(exe, 'rb') as f:
            binary = f.read()
            position = binary.find(b'Version 201')
            if position > 0:
                f.seek(position + 8, 0)  # seek to version string
                version = f.read(6)  # read version string
                return version.decode('ascii')
            else:
                return ''
    except OSError:
        print("Could not determine SHELXL version. Refinement might fail to run.")
        return ''


def find_shelxl_exe(shelxpath: str | None = None) -> str:
    """
    returns the appropriate shelxl executable
    """
    names = ['shelxl', 'xl']
    download = 'You can download SHELXL at http://shelx.uni-goettingen.de'
    exe = ''
    if shelxpath:
        return shelxpath
    for name in names:
        exe = which(name)
        if not exe:
            continue
        version = get_xl_version_string(exe)
        if not version and exe:
            # Newer versions don't have the string included anymore.
            return exe
        if not version:
            print('Your SHELXL version', exe, 'is too old for this Program')
            print('Please use SHELXL 2017 or above!')
            print(download)
            return exe
        version = version.split('/')
        if int(version[0]) < 2017:
            print('Your SHELXL version is too old. Please use SHELXL 2017 or above!')
            print(download)
        else:
            return exe
    return exe


class ShelxlRefine:
    """
    A class to do a shelxl refinement. It is only for shelxl 2017 and above!
    The resfilename should be without ending.
    """

    def __init__(self, shx: Shelxfile, resfile_path: Path, shelxpath: str | None = None) -> None:
        self.shx = shx
        self.shelxpath = shelxpath
        self.resfile_name = resfile_path.stem
        #: All files of the refinement live next to the res file.
        self.directory = resfile_path.resolve().parent
        self._shelx_command = find_shelxl_exe(shelxpath)
        self.backup_file = self.directory / f'{self.resfile_name}.shx-bak'
        self._acta_card = ''  # stores the ACTA values if acta is removed before refinement

        if not self._shelx_command:
            print('\nSHELXL executable not found in system path.\n')
            print('You can download SHELXL at http://shelx.uni-goettingen.de\n')

    def get_b_array(self) -> int:
        """
        Approximates the B array size to ensure refinement.
        """
        number_of_atoms = self.shx.atoms.number
        # This is a rough aproximation, but it works until you have a really high number of processors:
        barray = number_of_atoms * 8
        barray = max(3000, barray)
        return barray

    def remove_acta_card(self, acta_card: ACTA) -> None:
        """
        Removes ACTA x from reslist and stores value in self._acta_card.
        """
        if not acta_card:
            return
        self._acta_card = acta_card._textline.strip('\r\n')[:]
        del self.shx._reslist[self.shx.index_of(acta_card)]
        # acta_index = self.shx.index_of(acta_card)
        # self.shx.delete_on_write.update([acta_index])
        self.shx.acta = None

    def restore_acta_card(self) -> None:
        """
        Place ACTA after UNIT
        """
        if not self._acta_card:
            return
        acta = ACTA(self.shx, self._acta_card.split())
        self.shx._reslist.insert(self.shx.unit.index + 1, ' ')
        self.shx.acta = self.shx._assign_card(acta, self.shx.unit.index + 1)

    def backup_shx_file(self) -> None:
        """
        makes a copy of the res file
        make backup in shxsaves before every fragment fit.
        name: self.resfile_name-date-time-seconds.res
        """
        import datetime
        now = datetime.datetime.now()
        timestamp = (str(now.year) + '_' + str(now.month) + '_' + str(now.day) + '_' +
                     str(now.hour) + '-' + str(now.minute) + '-' + str(now.second))
        resfile = self.directory / f'{self.resfile_name}.res'
        bakup_dir = self.directory / 'shxsaves'
        try:
            copyfile(resfile, self.backup_file)
        except OSError:
            print(f'*** Unable to make backup file from {resfile}. ***')
            sys.exit()
        try:
            bakup_dir.mkdir(exist_ok=True)
        except OSError:
            print(f'*** Unable to create backup directory {bakup_dir}. ***')
        try:
            copyfile(resfile, bakup_dir / f'{self.resfile_name}_{timestamp}.res')
        except OSError:
            print(f'\n*** Unable to make backup file from {resfile} in shxsaves. ***')

    def pretty_shx_output(self, out: str) -> None:
        """
        selectively prints the output from shelx
        """
        if out.startswith(' +  Copyright(C)'):
            print(' SHELXL {}'.format(' '.join(out.split()[6:8])), end='')
        if out.startswith(' R1'):
            line = out[:].split()
            print(f' {line[0]}   {line[1]} {line[2][:6]:>6}', end='')
        if re.match(r'.*CANNOT RESOLVE (SAME|RIGU|SIMU|DELU)', out):
            print('\nWarning: Are you sure that all atoms are in the correct order?\n')
        if re.match(r'.*CANNOT\s+OPEN\s+FILE.*hkl.*', out):
            print('*** No hkl file found! ***')
            print('*** You need a proper hkl file to run SHELXL! ***')
            sys.exit()
        if re.match(r'.*\*\* Extinction \(EXTI\) or solvent.*', out):
            return
        if re.match(r'.*\*\* MERG code changed to 0', out):
            return
        if re.match(r'.*\*\* Bond\(s\) to .* ignored', out):
            return
        if re.match(r'.*\*\*.*', out):
            print('\n SHELXL says:')
            print(' {}'.format(out.strip('\n\r')), end='')
        if 'before cycle' in out:
            print(out, end='')
        if 'finished at' in out:
            print(out, end='')

    def run_shelxl(self, anis: bool = False, backup_before: bool = True) -> None:
        """
        This method runs shelxl 2013 on the res file self.resfile_name
        """
        if not self._shelx_command:
            print('Unable to refine.')
            return
        if anis:
            self.shx.insert_anis()
        hklfile = self.directory / f'{self.resfile_name}.hkl'
        if not hklfile.exists():
            print('You need a proper hkl file to run SHELXL.')
            sys.exit()
        if backup_before:
            self.backup_shx_file()
        print(sep_line)
        print(f' Running SHELXL "{self._shelx_command}" on "{self.resfile_name}" with "{self.shx.cycles}"')
        success = run_in_temporary_directory(self._shelx_command,
                                             self.directory / f'{self.resfile_name}.ins',
                                             b_array=self.get_b_array(),
                                             # output only the most importand things from shelxl:
                                             output=self.pretty_shx_output)
        if not success:
            print(sep_line)
            print('\nError: SHELXL terminated unexpectedly.')
            print('Check for errors in your SHELX input file!\n')
            sys.exit()
        lstfile = self.directory / f'{self.resfile_name}.lst'
        if lstfile.is_file():
            self.check_refinement_results(lstfile.read_text('latin1').splitlines(keepends=False))

    def check_refinement_results(self, list_file: list[str]) -> bool | None:
        """
        Does some checks if the refinement makes sense e.g. if the data to parameter
        ratio is in an acceptable range.
        """
        regex_final = r' Final Structure Factor Calculation.*'
        final_results = find_line(list_file, regex_final)
        # find data and parameters:
        try:
            dataobj = re.search(r'(\d+\s+data)', list_file[final_results + 4])
            data = float(dataobj.group(0).split()[0])
            parameterobj = re.search(r'(\d+\s+parameters)', list_file[final_results + 4])
            parameters = float(parameterobj.group(0).split()[0])
            restrobj = re.search(r'(\d+\s+restraints)', list_file[find_line(list_file, r" GooF = S =.*")])
            restraints = float(restrobj.group(0).split()[0])
        except AttributeError:
            if self.shx.debug:
                raise
            return False
        try:
            data_to_parameter_ratio = data / parameters
            restr_ratio = ((data + restraints) / parameters)
        except ZeroDivisionError:
            if self.shx.debug:
                raise
            return False
        lattline = find_line(list_file, r'^ LATT.*')
        centro = None
        if lattline:
            try:
                latt = int(list_file[lattline].split()[1])
            except ValueError:
                latt = 1
            if latt > 0:
                centro = True
            else:
                centro = False
        if centro and data_to_parameter_ratio < 10:
            print(f'*** Warning! The data/parameter ratio is getting low (ratio = {data_to_parameter_ratio:.1f})! ***'
                  f'\n*** but consider (data+restraints)/parameter = {restr_ratio:.1f} ***'
                  )
        if not centro and data_to_parameter_ratio < 7.5:
            print(f'*** Warning! The data/parameter ratio is getting low (ratio = {data_to_parameter_ratio:.1f})! ***'
                  f'\n*** but consider (data+restraints)/parameter = {restr_ratio:.1f} ***'
                  )


def run_in_temporary_directory(exe: str, insfile: Path, *, b_array: int,
                               output: Callable[[str], None] | None = None) -> bool:
    """Run SHELXL on *insfile* in a temporary directory.

    SHELXL limits the length of file and directory names. Its input files are
    copied to the temporary directory, too long names are truncated there, and
    its output files are copied back next to *insfile* under the original name.
    The ``.res`` file is only copied back if SHELXL succeeded.

    :param output: called with every line SHELXL writes to its console.
    :returns: whether SHELXL succeeded.
    """
    input_suffixes = ('.hkl', '.fab')
    name = _shelxl_name(insfile.stem)
    includes = [Path(line.lstrip('+').strip())
                for line in insfile.read_text(errors='replace').splitlines() if line.startswith('+')]
    if os.path.dirname(exe):
        exe = os.path.abspath(exe)
    with TemporaryDirectory(prefix='shx') as tmp:
        # Deep enough that "+../file" includes stay inside the temporary directory.
        depth = max((include.parts.count('..') for include in includes), default=0)
        work = Path(tmp, *['up'] * depth)
        work.mkdir(parents=True, exist_ok=True)
        copyfile(insfile, work / f'{name}.ins')
        for suffix in input_suffixes:
            if insfile.with_suffix(suffix).is_file():
                copyfile(insfile.with_suffix(suffix), work / f'{name}{suffix}')
        for include in includes:
            source = insfile.parent / include
            if not include.is_absolute() and source.is_file():
                (work / include).parent.mkdir(parents=True, exist_ok=True)
                copyfile(source, work / include)
        # A console window would flash up for every run from a GUI program.
        flags = getattr(subprocess, 'CREATE_NO_WINDOW', 0) if sys.platform == 'win32' else 0
        with subprocess.Popen([exe, f'-b{b_array}', name], cwd=work, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                              bufsize=1, text=True, encoding='latin-1',
                              errors='replace', creationflags=flags) as process:
            assert process.stdout is not None
            for line in process.stdout:
                if output is not None:
                    output(line)
        res = work / f'{name}.res'
        success = process.returncode == 0 and res.is_file() and res.stat().st_size >= 10
        for result in work.iterdir():
            # Not glob(), names may contain characters like "[".
            if result.stem != name or result.suffix in (*input_suffixes, '.ins') or (result == res and not success):
                continue
            copyfile(result, insfile.with_suffix(result.suffix))
    return success


def _backup_res_file(res: Path) -> None:
    """Copy *res* to ``<stem>.shx-bak`` and to ``shxsaves/``, next to it.

    The same backups :meth:`ShelxlRefine.backup_shx_file` makes, but with
    absolute paths, so nothing depends on the current directory.
    """
    import datetime

    backup = res.with_suffix('.shx-bak')
    try:
        copyfile(res, backup)
    except OSError as exc:
        raise RuntimeError(f'Unable to make a backup of {res}.') from exc
    now = datetime.datetime.now()
    timestamp = f'{now.year}_{now.month}_{now.day}_{now.hour}-{now.minute}-{now.second}'
    saves = res.parent / 'shxsaves'
    try:
        saves.mkdir(exist_ok=True)
        copyfile(res, saves / f'{res.stem}_{timestamp}.res')
    except OSError:
        print(f'*** Unable to make backup file from {res} in shxsaves. ***')


def run_refinement(text: str, resfile: str | Path, *, cycles: int | None = None,
                   backup_before: bool = True, output: Callable[[str], None] | None = None,
                   encoding: str = 'utf-8', shelxpath: str | None = None,
                   debug: bool = False, verbose: bool = False, anis: bool = False) -> Shelxfile:
    """Refine the model in *text* with SHELXL and return the refined model.

    Safe to call on any thread: it works on a model parsed from *text* rather
    than on a caller's object, uses absolute paths and the subprocess' own
    working directory instead of :func:`os.chdir`, and reports failure with
    :class:`RuntimeError` instead of :func:`sys.exit`.

    *text* is written as ``<stem>.ins`` next to *resfile* without its
    ``ACTA`` card, SHELXL is run on it (see :func:`run_in_temporary_directory`),
    and the ``<stem>.res`` it writes is read back.  If SHELXL fails, the
    previous ``.res`` stays untouched.

    :param cycles: overrides the number of least-squares cycles.
    :param anis: add ``ANIS`` to the ``.ins`` file for this run.
    :param backup_before: back up the ``.res`` before SHELXL overwrites it.
    :param output: called with every raw line SHELXL writes to its console
        (newline included), from the calling thread, while it runs.
    :param encoding: encoding of the ``.ins`` file and of the result.
    :raises RuntimeError: no SHELXL executable, no ``.hkl`` file, or a
        failed refinement.
    """
    from shelxfile import Shelxfile

    exe = find_shelxl_exe(shelxpath)
    if not exe:
        raise RuntimeError('No SHELXL executable (shelxl/xl) found on PATH.')
    resfile = Path(resfile).resolve()
    directory, stem = resfile.parent, resfile.stem
    if not (directory / f'{stem}.hkl').exists():
        raise RuntimeError(f'Cannot refine: {stem}.hkl not found next to {resfile.name}.')

    shx = Shelxfile(debug=debug, verbose=verbose)
    shx.read_string(text)
    shx.encoding = encoding
    if cycles is not None and shx.cycles is not None:
        shx.cycles.number = cycles
    ref = ShelxlRefine(shx, resfile, shelxpath=exe)
    ref.remove_acta_card(shx.acta)
    if anis:
        shx.insert_anis()
    shx.write_shelx_file(directory / f'{stem}.ins')

    res = directory / f'{stem}.res'
    if backup_before and res.exists():
        _backup_res_file(res)
    try:
        success = run_in_temporary_directory(exe, directory / f'{stem}.ins',
                                             b_array=ref.get_b_array(), output=output)
    except OSError as exc:
        raise RuntimeError(f'Could not run SHELXL ({exe}): {exc}') from exc
    if not success:
        raise RuntimeError('SHELXL terminated unexpectedly. '
                           'Check for errors in your SHELX input file!')

    refined = Shelxfile(debug=debug, verbose=verbose)
    refined.read_file(res)
    refined.encoding = encoding
    return refined


if __name__ == '__main__':
    pass
