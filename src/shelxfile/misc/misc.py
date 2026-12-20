# -*- encoding: utf-8 -*-
# möpß
#
# ----------------------------------------------------------------------------
# "THE BEER-WARE LICENSE" (Revision 42):
# <dkratzert@gmx.de> wrote this file. As long as you retain
# this notice you can do whatever you want with this stuff. If we meet some day,
# and you think this stuff is worth it, you can buy me a beer in return.
# Daniel Kratzert
# ----------------------------------------------------------------------------
#
import os
import re
import textwrap
from collections.abc import Iterable, Sequence
from math import radians, cos, sin, sqrt
from shutil import get_terminal_size

from time import time, perf_counter
from typing import Any

dsr_regex = re.compile(r'^rem\s+DSR\s+(PUT|REPLACE).*', re.IGNORECASE)


class ParseOrderError(Exception):
    def __init__(self, arg: str | None = None, debug: bool = False, verbose: bool = False) -> None:
        if debug or verbose:
            if arg:
                print(arg)
            else:
                print("*** WRONG ODER of INSTRUCTIONS ***")


class ParseNumError(Exception):
    def __init__(self, arg: str | None = None, debug: bool = False, verbose: bool = False) -> None:
        if debug or verbose:
            if arg:
                print(arg)
            print("*** WRONG NUMBER OF NUMERICAL PARAMETERS ***")


class ParseParamError(Exception):
    def __init__(self, arg: str | None = None, debug: bool = False, verbose: bool = False) -> None:
        if debug or verbose:
            if arg:
                print(arg)
            print("*** WRONG NUMBER OF PARAMETERS ***")


class ParseUnknownParam(Exception):
    def __init__(self, arg: str | None = None, debug: bool = False, verbose: bool = False) -> None:
        if debug or verbose:
            if arg:
                print(arg)
            print("*** UNKNOWN PARAMETER ***")


class ParseSyntaxError(Exception):
    def __init__(self, arg: str | None = None, debug: bool = False, verbose: bool = False) -> None:
        if debug or verbose:
            print("*** Syntax Error ***")


try:
    width, height = get_terminal_size()  # @UnusedVariable
except():
    width = 80
sep_line = (width - 1) * '-'


def remove_file(filename: str) -> bool | None:
    """
    removes the file "filename" from disk
    program exits when exit is true
    platon gets terminated if terminate is true
    """
    if os.path.isfile(filename):
        try:
            os.remove(filename)
        except(IOError, OSError):
            return False
        return True
    return None


def find_line(inputlist: list[str], regex: str, start: int | None = None) -> int:
    """
    returns the index number of the line where regex is found in the inputlist
    if stop is true, stop searching with first line found

    :param regex: regular expression to search
    :param start: line number where to start the search
    """
    regc = re.compile(regex, re.IGNORECASE)
    if start:
        for i, string in enumerate(inputlist[start:], start):
            if regc.match(string):
                return i  # returns the index number if regex found
    else:
        for i, string in enumerate(inputlist):
            if regc.match(string):
                return i  # returns the index number if regex found
    return -1  # returns -1 if no regex found


def which(name: str, flags: int = os.X_OK, exts: list[str] | None = None) -> list[str]:
    """
    Search PATH for executable files with the given name.

    On MS-Windows the only flag that has any meaning is os.F_OK. Any other
    flags will be ignored.
    """
    if exts is None:
        exts = ['.exe', '.EXE', '.bat']
    result = []
    # exts = filter(None, os.environ.get('PATHEXT', '').split(os.pathsep))
    path = os.getenv('PATH', None)
    if path is None:
        return []
    for p in os.getenv('PATH', '').split(os.pathsep):
        p = os.path.join(p, name)
        if os.access(p, flags):
            result.append(p)
        for e in exts:
            pext = p + e
            if os.access(pext, flags):
                result.append(pext)
    return result


def split_fvar_and_parameter(parameter: float) -> tuple[int, float]:
    """
    Returns the free variable and value of a given parameter e.g. 30.5 for the occupancy.
    :return (fvar: int, value: float)

    >>> split_fvar_and_parameter(30.5)
    (3, 0.5)
    >>> split_fvar_and_parameter(31.0)
    (3, 1.0)
    >>> split_fvar_and_parameter(-30.5)
    (-3, -0.5)
    >>> split_fvar_and_parameter(11.0)
    (1, 1.0)
    >>> split_fvar_and_parameter(-11.0)
    (-1, -1.0)
    >>> split_fvar_and_parameter(-10.33333333)
    (-1, -0.33333333)
    >>> split_fvar_and_parameter(19.5)
    (2, -0.5)
    >>> split_fvar_and_parameter(-29.5)
    (-3, 0.5)
    """
    fvar = int(abs(parameter) + 5) // 10
    if parameter < 0:
        fvar = -fvar
    return fvar, round(parameter - 10 * fvar, 8)


def resolve_fvar_encoded_value(value: float, shx: Any, fallback: float | None = None) -> float:
    """
    Resolves a SHELXL ``10*fvar + factor`` parameter (an atom's sof or U
    values, BEDE/LONE a, b1, b2 fields) against the free variables of *shx*:
    ``fvar > 1`` means ``factor * fv(fvar)``, ``fvar < -1`` means
    ``-factor * (1 - fv(abs(fvar)))``. Plain values and fixed parameters
    return their decoded value without looking up a free variable.

    :param value: the raw, possibly fvar-encoded value.
    :param shx: the owning Shelxfile instance (for ``shx.fvars`` access).
    :param fallback: returned when the free variable is undefined; defaults
        to the decoded factor.
    """
    fvar, factor = split_fvar_and_parameter(value)
    if abs(fvar) < 2:
        return factor
    try:
        if fvar > 0:
            return shx.fvars[fvar] * factor
        return -factor * (1.0 - shx.fvars[fvar])
    except IndexError:
        if shx.debug:
            raise ParseSyntaxError(debug=shx.debug, verbose=shx.verbose)
        if shx.verbose:
            print(f'*** Could not resolve free variable {fvar} of value {value} ***')
        return factor if fallback is None else fallback


def flatten(lis: Iterable) -> list:
    """
    Given a list, possibly nested to any level, return it flattened.
    From: http://code.activestate.com/recipes/578948-flattening-an-arbitrarily-nested-list-in-python/

    >>> flatten([['wer', 234, 'brdt5'], ['dfg'], [[21, 34,5], ['fhg', 4]]])
    ['wer', 234, 'brdt5', 'dfg', 21, 34, 5, 'fhg', 4]
    """
    new_lis = []
    for item in lis:
        if isinstance(item, (list, tuple)):
            new_lis.extend(flatten(item))
        else:
            new_lis.append(item)
    return new_lis


def vol_tetrahedron(a: list, b: list, c: list, d: list, cell: list | None = None) -> float:
    """
    Returns the volume of a terahedron spanned by four points.

    No cell is needed for orthogonal coordinates.

    e.g. A = (3, 2, 1), B = (1, 2, 4), C = (4, 0, 3), D = (1, 1, 7)
            |u1 u2 u3|
    v = 1/6*|v1 v2 v3|
            |w1 w2 w3|
    AB = (1-3, 2-2, 4-1) = (-2, 0, 3)
    AC = ...
    AD = ...
    V = 1/6[u,v,w]
              |-2,  0, 3|
    [u,v,w] = | 1, -2, 2| = 24-3-12 = 5
              |-2, -1, 6|
    V = 1/6*5
    >>> cell = (10.5086, 20.9035, 20.5072, 90, 94.13, 90)
    >>> a = (0.838817,   0.484526,   0.190081) # a ist um 0.01 ausgelenkt
    >>> b = (0.875251,   0.478410,   0.256955)
    >>> c = (0.789290,   0.456520,   0.301616)
    >>> d = (0.674054,   0.430194,   0.280727)
    >>> print('volume of Benzene ring atoms:')
    volume of Benzene ring atoms:
    >>> print(round(vol_tetrahedron(a, b, c, d, cell), 7))
    0.0633528
    """
    A = [float(i) for i in a]
    B = [float(i) for i in b]
    C = [float(i) for i in c]
    D = [float(i) for i in d]
    if cell:
        A = frac_to_cart(a, cell)
        B = frac_to_cart(b, cell)
        C = frac_to_cart(c, cell)
        D = frac_to_cart(d, cell)
    AB = subtract_vect(A, B)
    AC = subtract_vect(A, C)
    AD = subtract_vect(A, D)
    D = determinante([AB, AC, AD])
    return abs((D / 6))


def time_this_method(f: Any) -> Any:
    """
    Rather promitive way of timing a method. More advanced would be the profilehooks module.
    """
    from functools import wraps
    @wraps(f)
    def wrapper(*args, **kwargs):
        t1 = perf_counter()
        result = f(*args, **kwargs)
        t2 = perf_counter()
        print(f'Time for "{f.__name__ + "()"}": {(t2 - t1) * 1000:5.3} ms\n')
        return result

    return wrapper


def chunks(l: list, n: int) -> list:  # noqa: E741
    """
    returns successive n-sized chunks from l.
    """
    return [l[i:i + n] for i in range(0, len(l), n)]


def multiline_test(line: str) -> bool:
    """
    Test whether *line* is continued on the next line.

    *"Continuation lines are flagged by '=' at the end of a line, the
    instruction being continued on the next line which must start with
    one or more spaces."*  Only a **trailing** ``=`` continues a line; one
    in the middle means something else entirely, since *"all characters
    following '!' or '=' in an instruction line are ignored"*.

    Testing for ``=`` anywhere would make an ordinary title such as
    ``TITL foo  R = 0.40`` glue the following line onto itself and lose
    it.

    :param line: 'O1 3 -0.01453 1.66590 0.10966 11.00 0.05 ='
    """
    if not line.rstrip().endswith('='):
        return False
    # A '=' character in a rem line is not a line break!
    if line.startswith("REM") and not dsr_regex.match(line):
        return False
    return True


class TextLine:
    def __init__(self, initdata: Any) -> None:
        """
        #>>> t = TextLine('foo')
        #>>> t.id
        """
        self.data = initdata
        self.next: TextLine | None = None
        self.id = time()

    def get_data(self) -> Any:
        return self.data

    def get_next(self) -> 'TextLine | None':
        return self.next

    def set_data(self, newdata: Any) -> None:
        self.data = newdata

    def set_next(self, newnext: 'TextLine | None') -> None:
        self.next = newnext


class ResList:
    """
    Contains the lines of the res file as unordered linked list.
    """

    def __init__(self) -> None:
        """
        >>> res = ResList()
        >>> res
        <BLANKLINE>
        >>> res.append('zweiter')
        >>> res.add('erster')
        >>> res.add('dritter')
        >>> res.append('vierter')
        >>> res.size
        4
        >>> res.tail.get_data()
        'vierter'
        >>> res
        dritter
        erster
        zweiter
        vierter
        """
        self.head: TextLine | None = None
        self.tail: TextLine | None = None
        self.size: int = 0

    def __repr__(self) -> str:
        current = self.head
        datalist = []
        if not self.head:
            return ''
        while current != self.tail:
            datalist.append(current.get_data())
            current = current.get_next()
        datalist.append(self.tail.get_data())
        return "\n".join(datalist)

    def is_empty(self) -> bool:
        return self.head is None

    def add(self, item: Any) -> None:
        temp = TextLine(item)
        temp.set_next(self.head)
        self.head = temp
        self.size += 1

    def search(self, item: Any) -> bool:
        current = self.head
        found = False
        while current is not None and not found:
            if current.get_data() == item:
                found = True
            else:
                current = current.get_next()
        return found

    def remove(self, item: Any) -> None:
        current = self.head
        previous = None
        found = False
        while not found:
            if current.get_data() == item:
                found = True
            else:
                previous = current
                current = current.get_next()
        if previous is None:
            self.head = current.get_next()
        else:
            previous.setNext(current.get_next())
        self.size -= 1

    def append(self, item: Any) -> None:
        temp = TextLine(item)
        if not self.head:
            self.head = temp
        else:
            last = self.tail
            last.set_next(temp)
        self.tail = temp
        self.size += 1


def wrap_line(line: str) -> str:
    """
    Wraps long lines according to SHELXL syntax with = at end and space characters before the next line.
    The wrapping will only be at whitespace, not inside words.
    """
    maxlen = 80
    if len(line) < maxlen:
        return line
    if not line.strip(' \t\r\n\x00'):
        # Nothing to wrap. Blank lines are legal comments ("blank lines may
        # be added to improve readability"), and wrapping one would append a
        # continuation '=' that makes SHELXL glue the *next* line onto this
        # empty one. Returned unchanged so the padding survives verbatim.
        return line
    # Trailing whitespace carries no meaning, but files padded to a fixed
    # column width are common; counting the padding would wrap a short
    # instruction and leave the remainder as a whitespace continuation.
    line = line.rstrip()
    if len(line) <= maxlen:
        return line
    # A line that already ends with the continuation marker gets it back after
    # wrapping; wrapping it as text would append a second marker.
    continued = line.endswith('=')
    if continued:
        line = line[:-1].rstrip()
        if not line:
            return '='
    # A wrapped line gets ' =' appended, so the text itself may only fill
    # maxlen - 2 columns. Continuation lines carry their own indent in the chunk.
    chunks = textwrap.wrap(line, maxlen - 2, subsequent_indent='   ',
                           drop_whitespace=False, replace_whitespace=False)
    wrapped = []
    for n, chunk in enumerate(chunks):
        if n < len(chunks) - 1 or continued:
            # rstrip first: ``drop_whitespace=False`` can leave the chunk
            # ending in a space, and appending ' =' to that would emit
            # '  ='. Re-reading collapses the run, so the file would
            # change on every round-trip without anything being edited.
            chunk = chunk.rstrip() + ' =\n'
        wrapped.append(chunk)
    return ''.join(wrapped).removesuffix('\n') if continued else ''.join(wrapped)


def range_resolver(atoms_range: list[str], atom_names: list[str]) -> list[str]:
    """
    Resolves the atom names of ranges like "C1 > C5"
    and works for each restraint line separately.
    :param atoms_range: atoms with a range definition
    :param atom_names: names of atoms in the fragment
    """
    # dict with lists of positions of the > or < sign:
    rightleft = {'>': [], '<': []}
    for rl in rightleft:
        for num, i in enumerate(atoms_range):
            i = i.upper()
            if rl == i:
                # fill the dictionary:
                rightleft[rl].append(num)
    for rl in rightleft:
        # for each sign:
        for i in rightleft[rl]:
            # for each position of < or >:
            if rl == '>':
                # forward range
                left = atom_names.index(atoms_range[i - 1]) + 1
                right = atom_names.index(atoms_range[i + 1])
                atoms_range[i:i + 1] = atom_names[left:right]
            else:
                # backward range
                left = atom_names.index(atoms_range[i - 1])
                right = atom_names.index(atoms_range[i + 1]) + 1
                names = atom_names[right:left]
                names.reverse()  # counting backwards
                atoms_range[i:i + 1] = names
    return atoms_range


def walkdir(rootdir: str, include: str | list[str] = "", exclude: str | list[str] = "") -> list[str]:
    """
    Returns a list of files in all subdirectories with full path.
    :param rootdir: base path from which walk should start
    :param filter: list of file endings to include only e.g. ['.py', '.res']
    :return: list of files

    #>>> walkdir("../docs") #doctest: +REPORT_NDIFF +NORMALIZE_WHITESPACE +ELLIPSIS
    #['../docs/test.txt']
    #>>> walkdir("../setup/modpath.iss")
    #['../setup/modpath.iss']
    #>>> walkdir("../setup/modpath.iss", exclude=['.iss'])
    #[]
    #>>> walkdir("../docs", exclude=['.txt']) #doctest: +REPORT_NDIFF +NORMALIZE_WHITESPACE +ELLIPSIS
    #[]
    """
    results = []
    if not os.path.isdir(rootdir):
        if os.path.splitext(rootdir)[1] in exclude:
            return []
        return [rootdir]
    for root, sub_folders, files in os.walk(rootdir):
        for file in files:
            fullfilepath = os.path.join(root, file)
            if exclude and os.path.splitext(fullfilepath)[1] in exclude:
                continue
            if include:
                if os.path.splitext(fullfilepath)[1] in include:
                    results.append(os.path.normpath(fullfilepath).replace('\\', '/'))
            else:
                results.append(os.path.normpath(fullfilepath).replace('\\', '/'))
    return results


def frac_to_cart(frac_coord: list[float] | tuple[float, float, float], cell: list[float]) -> list[float]:
    """
    Converts fractional coordinates to cartesian coodinates
    :param frac_coord: [float, float, float]
    :param cell:       [float, float, float, float, float, float]
    """
    a, b, c, alpha, beta, gamma = cell
    x, y, z = frac_coord
    alpha = radians(alpha)
    beta = radians(beta)
    gamma = radians(gamma)
    cosastar = (cos(beta) * cos(gamma) - cos(alpha)) / (sin(beta) * sin(gamma))
    sinastar = sqrt(1 - cosastar ** 2)
    xc = a * x + (b * cos(gamma)) * y + (c * cos(beta)) * z
    yc = 0 + (b * sin(gamma)) * y + (-c * sin(beta) * cosastar) * z
    zc = 0 + 0 + (c * sin(beta) * sinastar) * z
    return [xc, yc, zc]


def frac_to_cart_fast(x: float, y: float, z: float, cell: Any) -> tuple[float, float, float]:
    """
    Fast fractional→Cartesian conversion using precomputed upper-triangular matrix
    scalars stored on a CELL object (_M00 … _M22).  Avoids all trig calls.

    :param x: fractional x
    :param y: fractional y
    :param z: fractional z
    :param cell: a CELL instance with precomputed ``_M00``…``_M22`` attributes
    :return: (xc, yc, zc) Cartesian coordinates
    """
    return (
        cell._M00 * x + cell._M01 * y + cell._M02 * z,
        cell._M11 * y + cell._M12 * z,
        cell._M22 * z,
    )


def cart_to_frac(cart_coord: list[float], cell: list[float]) -> tuple[float, float, float]:
    """
    converts cartesian coordinates to fractional coordinates
    :param cart_coord: [float, float, float]
    :param cell:       [float, float, float, float, float, float]
    """
    a, b, c, alpha, beta, gamma = cell
    xc, yc, zc = cart_coord
    alpha = radians(alpha)
    beta = radians(beta)
    gamma = radians(gamma)
    cosastar = (cos(beta) * cos(gamma) - cos(alpha)) / (sin(beta) * sin(gamma))
    sinastar = sqrt(1 - cosastar ** 2)
    z = zc / (c * sin(beta) * sinastar)
    y = (yc - (-c * sin(beta) * cosastar) * z) / (b * sin(gamma))
    x = (xc - (b * cos(gamma)) * y - (c * cos(beta)) * z) / a
    return x, y, z


def determinante(a: Sequence[Sequence[float]]) -> float:
    """
    return determinant of 3x3 matrix
    """
    return (a[0][0] * (a[1][1] * a[2][2] - a[2][1] * a[1][2])
            - a[1][0] * (a[0][1] * a[2][2] - a[2][1] * a[0][2])
            + a[2][0] * (a[0][1] * a[1][2] - a[1][1] * a[0][2]))


def subtract_vect(a: list[float], b: list[float]) -> tuple[float, float, float]:
    """
    subtract vector b from vector a
    Deprecated, use mpmath instead!!!
    :param a: [float, float, float]
    :param b: [float, float, float]
    """
    return (a[0] - b[0],
            a[1] - b[1],
            a[2] - b[2])


def matrix_multiply(A: Sequence[Sequence[float]], B: Sequence[Sequence[float]]) -> list[list[int | float]]:
    result: list[list[int | float]] = [[0 for _ in range(len(B[0]))] for _ in range(len(A))]
    for i in range(len(A)):
        for j in range(len(B[0])):
            result[i][j] = sum(A[i][k] * B[k][j] for k in range(len(B)))
    return result


def transpose_matrix(matrix: list[list[float]]) -> list[tuple]:
    return list(zip(*matrix))


def qr_decomposition(matrix: list[list[float]]) -> tuple[list[tuple], list[list[int | float]]]:
    n = len(matrix)
    Q = [[0.0] * n for _ in range(n)]
    R = [[0.0] * n for _ in range(n)]

    # Gram-Schmidt
    for i in range(n):
        Q[i] = [matrix[j][i] for j in range(n)]

        for j in range(i):
            R[j][i] = sum(Q[j][k] * Q[i][k] for k in range(n))
            Q[i] = [Q[i][k] - R[j][i] * Q[j][k] for k in range(n)]

        norm = sqrt(sum(Q[i][k] ** 2 for k in range(n)))
        R[i][i] = norm
        Q[i] = [Q[i][k] / norm for k in range(n)]

    Q_transposed = transpose_matrix(Q)
    return Q_transposed, R


def eigenvals(matrix: list[list[float]], iterations: int = 100) -> tuple[float, float, float]:
    """
    Calculates eigenvalues of a 3x3 matrix.
    """
    A = matrix
    for _ in range(iterations):
        Q, R = qr_decomposition(A)
        A = matrix_multiply(R, Q)
    eigenvalues = [A[i][i] for i in range(len(A))]
    return eigenvalues[2], eigenvalues[1], eigenvalues[0]


def build_conntable(
        coords: 'np.ndarray',
        types: list,
        parts: list,
        radii: 'np.ndarray | None' = None,
        extra_param: float = 1.2,
        symmgen: 'list[bool] | np.ndarray | None' = None,
) -> tuple:
    """Vectorised connectivity-table builder.

    Parameters
    ----------
    coords : ndarray of shape (N, 3)
        Cartesian atom positions (Å).
    types : list[str]
        Element symbols (length N).
    parts : list[int]
        SHELX disorder-part numbers (length N).
    radii : ndarray of shape (N,), optional
        Pre-computed covalent radii.  If *None*, looked up from *types*.
    extra_param : float
        Multiplier applied to the sum of covalent radii for bond detection
        (default 1.2).
    symmgen : list[bool] or ndarray of shape (N,), optional
        Per-atom flag indicating whether the atom was symmetry-generated.
        Required for the negative-PART exclusion rule.

    Returns
    -------
    tuple of (i, j) pairs with i < j, where i and j are indices into *coords*.
    """
    import numpy as np
    from shelxfile.misc.elements import get_radius_from_element

    n = len(coords)
    if n == 0:
        return ()

    coords = np.asarray(coords, dtype=np.float64)

    # pairwise distance matrix
    diff = coords[:, None, :] - coords[None, :, :]   # (N, N, 3)
    dists = np.linalg.norm(diff, axis=2)              # (N, N)

    # per-pair bond-distance thresholds
    if radii is None:
        radii = np.array([get_radius_from_element(t) for t in types], dtype=np.float64)
    else:
        radii = np.asarray(radii, dtype=np.float64)

    radii_sum = (radii[:, None] + radii[None, :]) * extra_param  # (N, N)

    # upper triangle (i < j), non-trivial distance, within 4 Å pre-filter
    triu = np.triu(np.ones((n, n), dtype=bool), k=1)
    bond_mask = triu & (dists > 0.01) & (dists <= 4.0) & (dists < radii_sum)

    if not np.any(bond_mask):
        return ()

    # Part filter: forbidden when both parts are non-zero and differ
    parts_arr = np.array(parts, dtype=np.int32)
    bond_mask &= ~(
            (parts_arr[:, None] != 0)
            & (parts_arr[None, :] != 0)
            & (parts_arr[:, None] != parts_arr[None, :])
    )

    # Negative-part filter: bonds crossing the asymmetric-unit / symmetry-copy
    # boundary are excluded for atoms with a negative part number.
    if symmgen is not None:
        symmgen_arr = np.asarray(symmgen, dtype=bool)
        neg_part = parts_arr < 0
        cross_boundary = symmgen_arr[:, None] != symmgen_arr[None, :]
        either_neg = neg_part[:, None] | neg_part[None, :]
        bond_mask &= ~(either_neg & cross_boundary)

    # H–H filter: skip bonds between two hydrogen atoms
    is_h = np.array([t in ('H', 'D') for t in types], dtype=bool)
    bond_mask &= ~(is_h[:, None] & is_h[None, :])

    rows, cols = np.where(bond_mask)
    return tuple(zip(rows.tolist(), cols.tolist()))


if __name__ == '__main__':
    matrix = [
        [0.1, 0.02, 0.03],
        [0.02, 0.2, 0.01],
        [0.03, 0.01, 0.15]
    ]
    import numpy as np

    eigenvalues1 = eigenvals(matrix)
    eigenvalues2 = np.linalg.eigvals(matrix)

    # Überprüfen, ob die Matrix NPD ist
    if any(ev <= 0 for ev in eigenvalues1):
        print("Die ADP-Matrix ist nicht positiv definit (NPD).")
    else:
        print("Die ADP-Matrix ist positiv definit.")
        print(eigenvalues1)
        print(eigenvalues2)
