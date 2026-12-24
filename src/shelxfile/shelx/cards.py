from __future__ import annotations

import re
from math import cos, radians, sqrt, sin
from collections.abc import Iterator
from typing import TYPE_CHECKING

from shelxfile.atoms.pairs import AtomPair
from shelxfile.edit.card_meta import (
    AfixDependency,
    AtomGrouping,
    AtomListSemantics,
    AtomReferencingCard,
    CardLifetime,
)
from shelxfile.misc.dsrmath import my_isnumeric, SymmetryElement, OrthogonalMatrix, Matrix
from shelxfile.misc.misc import chunks, ParseParamError, ParseNumError, \
    ParseOrderError, ParseSyntaxError, resolve_fvar_encoded_value

if TYPE_CHECKING:
    from shelxfile import Shelxfile
"""
SHELXL cards:

ABIN n1 n2
ACTA 2θfull[#]
AFIX mn d[#] sof[11] U[10.08]
ANIS n
ANIS names
ANSC six coefficients
ANSR anres[0.001]
BASF scale factors
BIND atom1 atom2
BIND m n
BLOC n1 n2 atomnames
BOND atomnames
BUMP s [0.02]
CELL λ a b c α β γ
CGLS nls[0] nrf[0] nextra[0]
CHIV V[0] s[0.1] atomnames
CONF atomnames max_d[1.9] max_a[170]
CONN bmax[12] r[#] atomnames or CONN bmax[12]
DAMP damp[0.7] limse[15]
DANG d s[0.04] atom pairs
DEFS sd[0.02] sf[0.1] su[0.01] ss[0.04] maxsof[1]
DELU s1[0.01] s2[0.01] atomnames
DFIX d s[0.02] atom pairs
DISP E f' f"[#] mu[#]
EADP atomnames
END
EQIV $n symmetry operation
EXTI x[0]
EXYZ atomnames
FEND
FLAT s[0.1] four or more atoms
FMAP code[2] axis[#] nl[53]
FRAG code[17] a[1] b[1] c[1] α[90] β[90] γ[90]
FREE atom1 atom2
FVAR osf[1] free variables
GRID sl[#] sa[#] sd[#] dl[#] da[#] dd[#]
HFIX mn U[#] d[#] atomnames
HKLF N[0] S[1] r11...r33[1 0 0 0 1 0 0 0 1] sm[1] m[0]
HTAB dh[2.0]
HTAB donor-atom acceptor-atom
ISOR s[0.1] st[0.2] atomnames
LATT N[1]
LAUE E
LIST m[#] mult[1]
L.S. nls[0] nrf[0] nextra[0]
MERG n[2]
MORE m[1]
MOVE dx[0] dy[0] dz[0] sign[1]
MPLA na atomnames
NCSY DN sd[0.1] su[0.05] atoms
NEUT
OMIT atomnames
OMIT s[-2] 2θ(lim)[180]
OMIT h k l
PART n sof
PLAN npeaks[20] d1[#] d2[#]
PRIG p[#]
REM
RESI class[ ] number[0] alias
RIGU s1[0.004] s2[0.004] atomnames
RTAB codename atomnames
SADI s[0.02] pairs of atoms
SAME s1[0.02] s2[0.04] atomnames
SFAC elements
SFAC E a1 b1 a2 b2 a3 b3 a4 b4 c f' f" mu r wt
SHEL lowres[infinite] highres[0]
SIMU s[0.04] st[0.08] dmax[2.0] atomnames
SIZE dx dy dz
SPEC del[0.2]
STIR sres step[0.01]
SUMP c sigma c1 m1 c2 m2 ...
SWAT g[0] U[2]
SYMM symmetry operation
TEMP T[20]
TITL [ ]
TWIN 3x3 matrix [-1 0 0 0 -1 0 0 0 -1] N[2]
TWST N[0]
UNIT n1 n2 ...
WGHT a[0.1] b[0] c[0] d[0] e[0] f[.33333]
WIGL del[0.2] dU[0.2]
WPDB n[1]
XNPD Umin[-0.001]
ZERR Z esd(a) esd(b) esd(c) esd(α) esd(β) esd(γ)
"""


class Residue:
    def __init__(self) -> None:
        self.shx: Shelxfile | None = None
        self._spline: list[str] = []
        self.residue_class: str = ''  # '' is the default class (with residue number 0)

    @property
    def residue_number(self) -> list[int]:
        if '_' in self._spline[0] and '$' not in self._spline[0]:
            _, suffix = self._spline[0].upper().split('_')
            if suffix.isdigit():
                # TODO: implement _+, _- and _*
                if '*' in suffix:
                    return list(self.shx.residues.residue_numbers.keys())  # type: ignore
                else:
                    return [int(suffix)]
        return self.shx.residues.residue_classes.get(self.residue_class, [0])  # type: ignore


class Restraint(Residue, AtomReferencingCard):

    #: Live input by default; :meth:`Shelxfile._append_card` re-tags cards
    #: parsed after ``END`` as inert output. See :class:`CardLifetime`.
    lifetime: CardLifetime = CardLifetime.INPUT

    #: How this card's flat ``atoms`` list is structured. See
    #: :class:`AtomGrouping`.
    ATOM_GROUPING: AtomGrouping = AtomGrouping.FLAT

    #: Fewest atoms the card still means something with. Only consulted
    #: when :attr:`atom_semantics` is ``EXPLICIT``: a card authored with
    #: no atoms is valid and must not be judged against this.
    MIN_ATOMS: int = 2

    #: What an empty atom list means for this card *class*. Instances
    #: authored without atoms get the class value; instances that name
    #: atoms are ``EXPLICIT``.
    EMPTY_MEANS: AtomListSemantics = AtomListSemantics.EXPLICIT

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        Base class for parsing restraints.
        """
        super().__init__()
        self.shx: Shelxfile = shx
        self.textline: str = ' '.join(spline)
        self.name: str | None = None
        self.atoms: list[str] = []
        #: Leading tokens of the source line: the card name (with any
        #: residue suffix) plus the numeric parameters, kept verbatim.
        self._prefix_tokens: list[str] = [spline[0]] if spline else []
        #: Atom tokens as parsed, used to detect later edits.
        self._original_atoms: tuple[str, ...] = ()

    @property
    def index(self) -> int:
        return self.shx.index_of(self)

    def delete(self) -> None:
        """
        Delete this restraint from the file: removes it from
        ``shx.restraints`` and from ``shx._reslist``.

        The atoms this restraint references are deliberately **not**
        touched.  Losing a restraint is a refinement decision and does not
        imply the atoms are unwanted; use the explicit
        ``ShelxDocument.delete_restraint_with_atoms()`` when that is
        intended.
        """
        self.shx.restraints.remove(self)

    def _parse_line(self, spline: list[str]) -> tuple[list[float], list[str]]:
        """
        Residues may be referenced by any instruction that allows atom names; the reference takes
        the form of the character '_' followed by either the residue class or number without intervening
        spaces.
        Individual atom names in an instruction may be followed by '_' and a residue number, but not by '_* ' or '_'
        and a residue class. If an atom name is not followed by a residue number, the current residue is
        assumed (unless overridden by a global residue number or class appended to the instruction
        codeword).
        """
        self._spline = spline
        if '_' in spline[0]:
            self.name, suffix = spline[0].upper().split('_')
            # a residue class has to start with a letter, but can contain numbers:
            if len(suffix) > 0 and re.match(r'[a-zA-Z]', suffix):
                self.residue_class: str = suffix
        else:
            self.name = spline[0].upper()
        self._set_defs_values()
        self._check_if_class_name_fits_to_command()
        params = []
        atoms = []
        for x in spline[1:]:
            if my_isnumeric(x):
                params.append(float(x))
            else:
                atoms.append(x)
        self._remember_source(spline, atoms)
        # if pairs:
        #    return params, self.get_atompairs(atoms)
        # else:
        return params, atoms

    def _remember_source(self, spline: list[str], atoms: list[str]) -> None:
        """Record what the source line looked like, for :meth:`__str__`.

        The card name and its numeric parameters are kept as the original
        *strings* rather than re-formatted from the parsed floats.  Two
        reasons: the user's own number formatting survives, and a default
        that came from a preceding ``DEFS`` instruction is never frozen
        into the file (``_set_defs_values`` resolves those into ``self.s``
        and friends, so re-emitting them would silently decouple the card
        from its ``DEFS``).
        """
        prefix = [spline[0]]
        for token in spline[1:]:
            if not my_isnumeric(token):
                break
            prefix.append(token)
        self._prefix_tokens = prefix
        self._original_atoms = tuple(atoms)

    def _get_atompairs(self, atoms: list[str]) -> list[AtomPair]:
        pairs = []
        for p in chunks(atoms, 2):
            pairs.append(AtomPair(*p))
        return pairs

    def _check_if_class_name_fits_to_command(self) -> None:
        if self.shx.debug and self.__class__.__name__ != self.name:
            print('*** Trying to parse restraint with wrong class ***')
            raise ParseSyntaxError(debug=self.shx.debug, verbose=self.shx.verbose)

    def _set_defs_values(self) -> None:
        # Beware! DEFS changes only the non-defined default values:
        # DEFS sd[0.02] sf[0.1] su[0.01] ss[0.04] maxsof[1]
        if self.shx.defs:  # and self.shx.defs.active:
            if self.name == 'DFIX':
                self.s = self.shx.defs.sd
            if self.name == 'SAME':
                self.s1 = self.shx.defs.sd
                self.s2 = self.shx.defs.sd * 2
            if self.name == 'SADI':
                self.s = self.shx.defs.sd
            if self.name == 'CHIV':
                self.s = self.shx.defs.sf
            if self.name == 'FLAT':
                self.s = self.shx.defs.sf
            if self.name == 'DELU':
                self.s1 = self.shx.defs.su
                self.s2 = self.shx.defs.su
            if self.name == 'SIMU':
                self.s = self.shx.defs.ss
                self.st = self.shx.defs.ss * 2

    def _paircheck(self) -> None:
        if not self.atoms:
            return
        if len(self.atoms) % 2 != 0 and (self.shx.debug or self.shx.verbose):
            print('*** Wrong number of numerical parameters ***')
            print('Instruction: {}'.format(self.textline))
            if self.shx.debug:
                raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)

    def __iter__(self) -> Iterator[str]:
        for x in str(self).split():
            yield x

    def __repr__(self) -> str:
        return str(self)

    @property
    def atoms_were_edited(self) -> bool:
        """``True`` once :attr:`atoms` differs from what was parsed."""
        return tuple(self.atoms) != self._original_atoms

    @property
    def atom_grouping(self) -> AtomGrouping:
        """How to interpret :attr:`atoms` for this instance.

        Defaults to the class value; ``SAME`` overrides it because the
        residue suffix changes the card's meaning.
        """
        return self.ATOM_GROUPING

    @property
    def is_atom_linked(self) -> bool:
        """Whether this card should participate in atom bookkeeping.

        Excludes inert post-``END`` output, cards that reference no atoms
        by design, and bare directives.
        """
        return (self.lifetime is CardLifetime.INPUT
                and self.atom_semantics is AtomListSemantics.EXPLICIT)

    def __str__(self) -> str:
        """Render the card, regenerating only when its atoms were edited.

        An untouched card is echoed exactly as it was read, so loading and
        writing a file never reflows instructions nobody asked about.  Once
        :attr:`atoms` has been changed the atom list is rebuilt from it,
        while the original name and numeric parameters are reused verbatim.

        Post-``END`` cards are inert output and are always echoed; see
        :class:`CardLifetime`.
        """
        if self.lifetime is not CardLifetime.INPUT:
            return self.textline
        if not self.atoms_were_edited:
            return self.textline
        return ' '.join([*self._prefix_tokens, *self.atoms])

    def split(self) -> list[str]:
        return str(self).split()


class Command:
    """
    A class to parse all general commands except restraints.
    """

    #: Live input by default; cards parsed after ``END`` are re-tagged as
    #: inert output. See :class:`CardLifetime`.
    lifetime: CardLifetime = CardLifetime.INPUT

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        self._shx: Shelxfile = shx
        self.shx: Shelxfile = shx
        self._spline: list[str] = spline
        self.residue_class: str = ''
        self._textline: str = ' '.join(spline)
        #: Source tokens before and after the atom names, kept verbatim.
        #: Two lists rather than one because the atom list is not always
        #: last: ``CONF atomnames max_d max_a`` puts numbers *after* it.
        self._prefix_tokens: list[str] = list(spline)
        self._suffix_tokens: list[str] = []
        #: Atom tokens as parsed, used to detect later edits.
        self._original_atoms: tuple[str, ...] = ()

    def _parse_line(self, spline: list[str], intnums: bool = False) -> tuple[list[int | float], list[str]]:
        """
        :param spline: Split shelxl line
        :param intnums: if numerical parameters should be integer
        :return: Tuple of (numerical parameter, words)
        """
        if '_' in spline[0]:
            self._card_name, suffix = spline[0].upper().split('_')
        else:
            self._card_name = spline[0].upper()
        numparams = []
        words = []
        for x in spline[1:]:  # all values after SHELX card
            if str.isdigit(x[0]) or x[0] in '+-':
                if intnums:
                    numparams.append(int(x))
                else:
                    numparams.append(float(x))
            else:
                words.append(x)
        self._remember_source(spline, words)
        return numparams, words

    def _remember_source(self, spline: list[str], atoms: list[str]) -> None:
        """Record where the atom names sat in the source line.

        Everything before the first atom token and everything after the
        last is kept as the original *strings*, so regenerating an edited
        card preserves the author's own number formatting and any
        trailing parameters.
        """
        if not atoms:
            self._prefix_tokens = list(spline)
            self._suffix_tokens = []
            self._original_atoms = ()
            return
        first = spline.index(atoms[0])
        last = len(spline) - 1 - spline[::-1].index(atoms[-1])
        self._prefix_tokens = spline[:first]
        self._suffix_tokens = spline[last + 1:]
        self._original_atoms = tuple(atoms)

    @property
    def atoms_were_edited(self) -> bool:
        """``True`` once this card's atom list differs from the source.

        Uses :attr:`referenced_atoms` rather than a raw ``atoms``
        attribute so cards that keep their operands in named fields
        (``FREE``'s ``atom1``/``atom2``, ``HTAB``'s donor/acceptor) are
        covered by the same rule.
        """
        current = getattr(self, 'referenced_atoms', None)
        if current is None:
            return False
        return tuple(current) != self._original_atoms

    def set(self, value: str) -> None:
        self.__init__(self._shx, value.split())

    @property
    def index(self) -> int:
        return self._shx.index_of(self)

    @property
    def position(self) -> int:
        return self.index

    def __iter__(self) -> Iterator[str]:
        for x in self.__repr__().split():
            yield x

    def split(self) -> list[str]:
        return str(self).split()

    def __str__(self) -> str:
        """Render the card, regenerating only when its atoms were edited.

        Mirrors :meth:`Restraint.__str__`: an untouched card is echoed
        exactly as it was read, so loading and writing a file never
        reflows instructions nobody asked about.  Without this, trimming
        an atom out of a ``BOND``/``ANIS``/``HFIX``/``MPLA`` list would
        never reach the file and the card would be left naming a deleted
        atom.

        Post-``END`` cards are inert output and are always echoed; see
        :class:`CardLifetime`.
        """
        if self.lifetime is not CardLifetime.INPUT:
            return self._textline
        if not self.atoms_were_edited:
            return self._textline
        return ' '.join(
            [*self._prefix_tokens, *self.referenced_atoms, *self._suffix_tokens]
        )

    def __repr__(self) -> str:
        return str(self)


class ABIN(Command):

    def __init__(self, shx, spline):
        """
        ABIN n1 n2
        """
        super(ABIN, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        if len(p) > 0:
            self.n1 = p[0]
        if len(p) > 1:
            self.n2 = p[1]


class ANIS(Command, AtomReferencingCard):

    # 'ANIS on its own ... makes all following non-hydrogen atoms anisotropic.'
    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    # 'The named atoms are made anisotropic' -- one at a time, so a
    # single-atom ANIS is valid and must not be treated as spent.
    MIN_ATOMS = 1

    def __init__(self, shx, spline: list):
        """
        ANIS
        ANIS n
        ANIS names

        Make either all atoms anisotropic (with just ANIS) or specific atoms with ANIS names.
        Also, wildcards like 'ANIS $CL' would make all chlorine atoms anisotropic.
        Since ANIS, like other instructions, applies to the current residue unless otherwise specified,
        ANIS_* $S would be required to make the sulfur atoms in all residues anisotropic.
        ANIS n makes the next n isotropic non-hydrogen atoms anisotropic.
        """
        super(ANIS, self).__init__(shx, spline)
        p, self.atoms = self._parse_line(spline)
        self.over_all = True
        if len(p) > 0:
            self.over_all = False
            self.n = p[0]
        if len(self.atoms) > 0:
            self.over_all = False

    def __bool__(self):
        return True


class MPLA(Command, AtomReferencingCard):

    # 'A least-squares plane is calculated through the first na of the
    # named atoms ... na must be at least 3.'
    MIN_ATOMS = 3

    def __init__(self, shx, spline: list):
        """
        MPLA na atomnames
        """
        super(MPLA, self).__init__(shx, spline)
        p, self.atoms = self._parse_line(spline, intnums=True)
        self.na: int | None = None
        if len(p) > 0:
            self.na = p[0]

    @property
    def na_is_consistent(self) -> bool:
        """Whether ``na`` still fits the atom list.

        ``na`` counts how many of the named atoms define the plane, so it
        is coupled to the list rather than independent of it.  Losing an
        atom can leave ``na`` larger than the list, which SHELXL cannot
        satisfy.  "na must be at least 3."
        """
        if self.na is None:
            return True
        return self.MIN_ATOMS <= self.na <= len(self.atoms)

    def clamp_na(self) -> bool:
        """Bring ``na`` back within range after the atom list shrank.

        :returns: ``True`` if the value changed.  ``False`` when it was
            already consistent, or when too few atoms remain for a plane
            at all -- in that case the card itself is beyond saving and
            the caller should remove it.
        """
        if self.na is None or self.na_is_consistent:
            return False
        if len(self.atoms) < self.MIN_ATOMS:
            return False
        self.na = len(self.atoms)
        self._prefix_tokens = [self._prefix_tokens[0], str(self.na)]
        return True


class MORE(Command):

    def __init__(self, shx, spline: list):
        """
        MORE m[1]
        """
        super(MORE, self).__init__(shx, spline)
        self.m = 1
        p, _ = self._parse_line(spline, intnums=True)
        self.m = p[0]


class CELL(Command):

    def __init__(self, shx, spline: list):
        """
        CELL λ a b c α β γ
        """
        super(CELL, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self._cell_list = []
        if len(p) > 0:
            self.wavelen = float(p[0])
        if len(p) > 6:
            self._cell_list = p[1:]
            self.a = p[1]
            self.b = p[2]
            self.c = p[3]
            self.alpha = p[4]
            self.beta = p[5]
            self.gamma = p[6]
            self.cosal = cos(radians(self.alpha))
            self.cosbe = cos(radians(self.beta))
            self.cosga = cos(radians(self.gamma))
            self.V = self.volume
            self.o = OrthogonalMatrix(self.a, self.b, self.c, self.alpha, self.beta, self.gamma)
            # Precompute flat matrix elements for fast frac→cart (avoids trig per atom).
            # The orthogonalisation matrix is upper-triangular:
            #   [M00 M01 M02]   [a  b·cos γ  c·cos β          ]
            #   [ 0  M11 M12] = [0  b·sin γ  c·(cos α-cos β·cos γ)/sin γ]
            #   [ 0   0  M22]   [0  0        V/(a·b·sin γ)    ]
            _vals = self.o.m.values
            self._M00: float = _vals[0][0]
            self._M01: float = _vals[0][1]
            self._M02: float = _vals[0][2]
            self._M11: float = _vals[1][1]
            self._M12: float = _vals[1][2]
            self._M22: float = _vals[2][2]
            # calculate reciprocal lattice vectors:
            self.astar = (self.b * self.c * sin(radians(self.alpha))) / self.V
            self.bstar = (self.a * self.c * sin(radians(self.beta))) / self.V
            self.cstar = (self.a * self.b * sin(radians(self.gamma))) / self.V
            # matrix with the reciprocal lattice vectors:
            self.N = Matrix([[self.astar, 0, 0],
                             [0, self.bstar, 0],
                             [0, 0, self.cstar]])
        else:
            raise ParseSyntaxError(debug=shx.debug, verbose=shx.verbose)

    @property
    def volume(self) -> float:
        """
        calculates the volume of a unit cell
        """
        try:
            ca, cb, cg = cos(radians(self.alpha)), cos(radians(self.beta)), cos(radians(self.gamma))
            v = self.a * self.b * self.c * sqrt(1 + 2 * ca * cb * cg - ca ** 2 - cb ** 2 - cg ** 2)
        except AttributeError:
            # No valid celll
            v = 0.0
        return v

    def __iter__(self):
        return iter(self._cell_list)

    def __getitem__(self, item: slice | int) -> list[float] | float:
        return self._cell_list[item]


class ZERR(Command):

    def __init__(self, shx, spline: list):
        """
        ZERR Z esd(a) esd(b) esd(c) esd(α) esd(β) esd(γ)
        """
        super(ZERR, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.Z = 1
        if len(p) > 0:
            self.Z = p[0]
        if len(p) > 6:
            self.esd_list = p[1:]
            self.esd_a = p[0]
            self.esd_b = p[1]
            self.esd_c = p[2]
            self.esd_al = p[3]
            self.esd_be = p[4]
            self.esd_ga = p[5]


class AFIX(Command):

    def __init__(self, shx, spline: list):
        """
        AFIX mn d[#] sof[11] U[10.08]
        """
        super(AFIX, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.U = 10.08
        self.sof = 11.0
        self.mn = None
        self.d = None
        if len(p) > 0:
            self.mn = int(p[0])
        if len(p) > 1:
            self.d = p[1]
        if len(p) > 2:
            self.sof = p[2]
        if len(p) > 3:
            self.U = p[3]

    def __bool__(self):
        if self.mn and self.mn > 0:
            return True
        else:
            return False

    @property
    def dependency(self) -> AfixDependency:
        """What kind of positional dependency this group's ``n`` digit sets up."""
        return AfixDependency.from_code(self.mn)


class Residues:

    def __init__(self, shx: Shelxfile) -> None:
        self.shx = shx
        self.all_residues: list[RESI] = []
        self.residue_classes: dict[str, list[int]] = {}  # class: numbers

    def append(self, resi: RESI) -> None:
        """
        Adds a new residues to the list of residues.
        """
        self.all_residues.append(resi)
        # Collect dict with class: numbers
        if resi.residue_class in self.residue_classes:
            self.residue_classes[resi.residue_class].append(resi.residue_number)
        else:
            self.residue_classes[resi.residue_class] = [resi.residue_number]

    @property
    def residue_numbers(self) -> dict[int, str]:
        return dict((x.residue_number, x.residue_class) for x in self.shx.residues.all_residues)

    def remove(self, resi: RESI) -> None:
        """Remove *resi* from the model and from ``_reslist``.

        The mirror image of :meth:`append`, including its bookkeeping.
        ``residue_classes`` maps a class to a *list* of numbers and may
        legitimately hold the same number twice (a class split across
        several ``RESI`` cards), so exactly one entry is dropped rather
        than every match.  A class left with no numbers is removed
        entirely, otherwise later lookups would see a class that no
        residue belongs to.
        """
        try:
            self.all_residues.remove(resi)
        except ValueError:
            return
        numbers = self.residue_classes.get(resi.residue_class)
        if numbers is not None:
            if resi.residue_number in numbers:
                numbers.remove(resi.residue_number)
            if not numbers:
                del self.residue_classes[resi.residue_class]
        try:
            self.shx.remove_from_reslist(resi)
        except ValueError:
            pass


class RESI(Command):

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        RESI class[ ] number[0] alias
        """
        super().__init__(shx, spline)
        self.shx = shx
        self.residue_class = ''
        self.residue_number: int = 0
        self.alias: int | None = None
        self.chain_id: str | None = None
        self._textline: str = ' '.join(spline)
        if len(spline) < 2 and (self.shx.debug or self.shx.verbose):
            print('*** Wrong RESI definition found! Check your RESI instructions ***')
            raise ParseParamError(debug=self.shx.debug, verbose=self.shx.verbose)
        self._get_resi_definition(spline)
        if self.residue_number < -999 or self.residue_number > 9999:
            if self.shx.debug or self.shx.verbose:
                print('*** Invalid residue number given. ****')
            if self.shx.debug:
                raise ParseSyntaxError(debug=self.shx.debug, verbose=self.shx.verbose)

    def _get_resi_definition(self, resi: list[str]) -> tuple[str, int, str | None, int | None]:
        """
        RESI class[ ] number[0] alias

        Returns the residue number and class of a string like 'RESI TOL 1'
        or 'RESI 1 TOL'

        Residue names may now begin with a digit.
        They must however contain at least one letter

        Allowed residue numbers is now from -999 to 9999 (2017/1)
        """
        alpha = re.compile('[a-zA-Z]')
        for x in resi:
            if alpha.search(x):
                if ':' in x:
                    # contains ":" thus must be a chain-id+number
                    self.chain_id, self.residue_number = x.split(':')[0], int(x.split(':')[1])
                else:
                    # contains letters, must be a name (class)
                    self.residue_class = x
            else:
                # everything else can only be a number
                if self.residue_number > 0:
                    self.alias = int(x)
                else:
                    try:
                        self.residue_number = int(x)
                    except ValueError:
                        self.residue_number = 0
        return self.residue_class, self.residue_number, self.chain_id, self.alias

    def __bool__(self) -> bool:
        if self.residue_number > 0:
            return True
        else:
            return False


class PART(Command):

    def __init__(self, shx, spline: list):
        """
        PART n sof
        """
        super(PART, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.sof = 11.0
        self.n = 0
        try:
            self.n = int(p[0])
        except(ValueError, IndexError):
            if self.shx.debug or self.shx.verbose:
                print('*** Wrong PART definition in line {} found! '
                      'Check your PART instructions ***'.format(shx.error_line_num))
                if self.shx.debug:
                    raise ParseSyntaxError(debug=True)
            self.n = 0
        if len(p) > 1:
            self.sof = float(p[1])

    def __bool__(self):
        if self.n > 0:
            return True
        else:
            return False


class XNPD(Command):

    def __init__(self, shx, spline: list):
        """
        XNPD Umin[-0.001]
        """
        super(XNPD, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.Umin = -0.001
        if len(p) > 0:
            self.Umin = p[0]


class SIZE(Command):

    def __init__(self, shx, spline: list):
        """
        SIZE dx dy dz
        """
        super(SIZE, self).__init__(shx, spline)
        self.dx, self.dy, self.dz = None, None, None
        p, _ = self._parse_line(spline)
        if len(p) > 0:
            self.dx = p[0]
        if len(p) > 1:
            self.dy = p[1]
        if len(p) > 2:
            self.dz = p[2]

    def _as_text(self):
        if all([self.dx, self.dy, self.dz]):
            return "SIZE {:,g} {:,g} {:,g}".format(self.dx, self.dy, self.dz)
        else:
            return ""

    @property
    def max(self):
        return max(self.dx, self.dy, self.dz)

    @property
    def mid(self):
        return sorted([self.dx, self.dy, self.dz])[1]

    @property
    def min(self):
        return min(self.dx, self.dy, self.dz)

    def __repr__(self):
        return self._as_text()

    def __str__(self):
        return self._as_text()


class SHEL(Command):

    def __init__(self, shx, spline: list):
        """
        SHEL lowres[infinite] highres[0]
        """
        super(SHEL, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        self.lowres = None
        self.highres = None
        if len(params) > 0:
            self.lowres = params[0]
        if len(params) > 1:
            self.highres = params[1]


class WIGL(Command):

    def __init__(self, shx, spline: list):
        """
        WIGL del[0.2] dU[0.2]
        """
        super(WIGL, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.d = 0.2
        self.dU = 0.2
        if len(p) > 0:
            self.d = p[0]
        if len(p) > 1:
            self.dU = p[1]


class WPDB(Command):

    def __init__(self, shx, spline: list):
        """
        WPDB n[1]
        """
        super(WPDB, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.n = 1
        if len(p) > 0:
            self.n = p[0]


class SPEC(Command):

    def __init__(self, shx, spline: list):
        """
        SPEC d[0.2]
        """
        super(SPEC, self).__init__(shx, spline)
        self.d = None
        p, _ = self._parse_line(spline)
        if len(p) > 0:
            self.d = p[0]


class STIR(Command):

    def __init__(self, shx, spline: list):
        """
        STIR sres step[0.01]
        """
        super(STIR, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.step = 0.01
        self.sres = None
        if len(p) > 0:
            self.sres = p[0]
        if len(p) > 1:
            self.step = p[1]

    def __repr__(self):
        return "STIR {} {}".format(self.sres if self.sres else '', self.step)

    def __str__(self):
        return "STIR {} {}".format(self.sres if self.sres else '', self.step)


class TWST(Command):

    def __init__(self, shx, spline: list):
        """
        TWST N[0] (N[1] after SHELXL-2018/3)
        Twin component number to be used for the completeness and Friedel completeness statistics.
        """
        super(TWST, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.N = 1
        if len(p) > 0:
            self.N = p[0]


class RTAB(Command):

    def __init__(self, shx, spline: list):
        """
        RTAB codename atomnames
        """
        super(RTAB, self).__init__(shx, spline)
        self.code = spline.pop(1)
        _, self.atoms = self._parse_line(spline)


class PRIG(Command):

    def __init__(self, shx, spline: list):
        """
        PRIG p[#]
        """
        super(PRIG, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        if len(params) > 0:
            self.p = params[0]


class PLAN(Command):

    def __init__(self, shx, spline: list):
        """
        PLAN npeaks[20] d1[#] d2[#]
        """
        self.shx = shx
        super(PLAN, self).__init__(shx, spline)
        self.npeaks = 20
        self.d1 = None
        self.d2 = None
        params, _ = self._parse_line(spline)
        if len(params) > 0:
            self.npeaks = int(params[0])
        if len(params) > 1:
            self.d1 = params[1]
        if len(params) > 2:
            self.d2 = params[2]

    def __repr__(self):
        return f'PLAN {self.npeaks:,g}{" " if self.d1 else ""}{self.d1 if self.d1 is not None else ""}' \
               f'{" " if self.d2 else ""}{self.d2 if self.d2 is not None else ""}'


class EQIV(Command):
    """``EQIV $n symmetry operation``

    Defines a symmetry operation that other instructions reference by
    appending ``_$n`` to an atom name, e.g. ``DFIX C1 C2_$2``.

    Two rules from the SHELXL manual shape how this card may be handled:

    * *"Such a symmetry operation must be defined before it is used"* --
      an ``EQIV`` is position-sensitive and must never be moved below its
      first reference.
    * *"The same $n may not appear on two separate EQIV instructions"* --
      ids are unique, so they may be removed but never renumbered.
    """

    #: Valid range of the ``$n`` identifier, per the SHELXL manual.
    MIN_NUMBER = 1
    MAX_NUMBER = 511

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        super().__init__(shx, spline)
        self.number: int | None = None
        self.symmop: str = ''
        self._tokens: list[str] = spline[1:]
        if len(spline) < 2 or not spline[1].startswith('$'):
            if shx.debug or shx.verbose:
                print('*** Invalid EQIV instruction: missing $n identifier ***')
            if shx.debug:
                raise ParseSyntaxError(debug=shx.debug, verbose=shx.verbose)
            return
        try:
            self.number = int(spline[1][1:])
        except ValueError:
            if shx.debug or shx.verbose:
                print(f'*** Invalid EQIV identifier {spline[1]!r} ***')
            if shx.debug:
                raise ParseNumError(debug=shx.debug, verbose=shx.verbose) from None
            return
        if not self.MIN_NUMBER <= self.number <= self.MAX_NUMBER:
            if shx.debug or shx.verbose:
                print(f'*** EQIV number {self.number} outside '
                      f'{self.MIN_NUMBER}..{self.MAX_NUMBER} ***')
            if shx.debug:
                raise ParseNumError(debug=shx.debug, verbose=shx.verbose)
        self.symmop = ' '.join(spline[2:])

    @property
    def id(self) -> str:
        """The reference token, e.g. ``'$2'``."""
        return f'${self.number}' if self.number is not None else ''

    def __getitem__(self, item: int) -> str:
        """Index the raw tokens after the card name.

        :attr:`Shelxfile.eqiv` used to hold plain ``spline[1:]`` lists, and
        code such as ``entry[0] == '$2'`` relies on that shape.  Keeping it
        working avoids breaking callers now that entries are real cards.
        """
        return self._tokens[item]

    def __len__(self) -> int:
        return len(self._tokens)


class FRAG(Command):

    def __init__(self, shx, spline: list):
        """
        FRAG code[17] a[1] b[1] c[1] α[90] β[90] γ[90]
        """
        super(FRAG, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        self.code = params[0]
        self.cell = params[1:7]


class FREE(Command, AtomReferencingCard):

    #: Both operands name one bond, so losing either kills the card.
    ATOM_GROUPING = AtomGrouping.PAIRS
    MIN_ATOMS = 2

    def __init__(self, shx, spline: list):
        """
        FREE atom1 atom2
        """
        super(FREE, self).__init__(shx, spline)
        _, atoms = self._parse_line(spline)
        self.atom1 = None
        self.atom2 = None
        try:
            self.atom1 = atoms[0]
            self.atom2 = atoms[1]
        except IndexError:
            raise ParseParamError(debug=shx.debug, verbose=shx.verbose)
        # Re-record against what was actually stored, so a malformed line
        # cannot make the card look edited and get rewritten.
        self._remember_source(spline, self.referenced_atoms)

    @property
    def referenced_atoms(self) -> list[str]:
        """``FREE`` keeps its operands in named fields, not a list."""
        return [a for a in (self.atom1, self.atom2) if a]


class FMAP(Command):
    """
    FMAP code[2] axis[#] nl[53]
    """

    def __init__(self, shx, spline: list):
        super(FMAP, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        self.code = None
        self.axis = None
        self.nl = None
        if len(params) > 0:
            self.code = params[0]
        if len(params) > 1:
            self.axis = params[1]
        if len(params) > 2:
            self.nl = params[2]


class MOVE(Command):

    def __init__(self, shx, spline: list):
        """
        MOVE dx[0] dy[0] dz[0] sign[1]
        """
        super(MOVE, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        self.dxdydz = None
        self.sign = None
        if len(params) > 2:
            self.dxdydz = params[:3]
        if len(params) > 3:
            self.sign = params[3]


class MERG(Command):

    def __init__(self, shx, spline: list):
        """
        MERG n[2]
        """
        super(MERG, self).__init__(shx, spline)
        self.n = None
        _n, _ = self._parse_line(spline)
        if len(_n) > 0:
            self.n = _n[0]


class HTAB(Command, AtomReferencingCard):

    #: ``HTAB dh`` sets a search distance and names nothing; only the
    #: two-atom form references atoms.
    EMPTY_MEANS = AtomListSemantics.DIRECTIVE_WHEN_EMPTY
    ATOM_GROUPING = AtomGrouping.PAIRS
    MIN_ATOMS = 2

    def __init__(self, shx, spline: list):
        """
        HTAB dh[2.0]
        HTAB donor-atom acceptor-atom
        """
        super(HTAB, self).__init__(shx, spline)
        self.dh = None
        self.donor = None
        self.acceptor = None
        dh, atoms = self._parse_line(spline)
        if dh:
            self.dh = dh[0]
        if len(atoms) == 2:
            self.donor = atoms[0]
            self.acceptor = atoms[1]
        # Re-record against what was actually stored: a line with a
        # different number of names keeps its text rather than being
        # rewritten from two empty fields.
        self._remember_source(spline, self.referenced_atoms)

    @property
    def referenced_atoms(self) -> list[str]:
        """Donor first, then acceptor.

        Order matters: *"Only the acceptor atom may specify a symmetry
        operation (_$n) because CIF requires this."*
        """
        return [a for a in (self.donor, self.acceptor) if a]


class GRID(Command):

    def __init__(self, shx, spline: list):
        """
        GRID sl[#] sa[#] sd[#] dl[#] da[#] dd[#]
        """
        super(GRID, self).__init__(shx, spline)
        params, _ = self._parse_line(spline)
        if len(params) > 0:
            self.sl = params[0]
        if len(params) > 1:
            self.sa = params[1]
        if len(params) > 2:
            self.sd = params[2]
        if len(params) > 3:
            self.dl = params[3]
        if len(params) > 4:
            self.da = params[4]
        if len(params) > 5:
            self.dd = params[5]


class ACTA(Command):

    def __init__(self, shx, spline: list):
        """
        ACTA 2θfull[#] (NOHKL)
        """
        super(ACTA, self).__init__(shx, spline)
        self.twotheta, self.nohkl = self._parse_line(spline)
        self.shx = shx

    def _as_str(self):
        if self.twotheta:
            return f"ACTA {self.twotheta[0]:,g}"
        else:
            return "ACTA"

    def __repr__(self):
        return self._as_str()

    def __str__(self):
        return self._as_str()


class BLOC(Command, AtomReferencingCard):

    # 'A BLOC instruction that does not refer to any atoms refines all
    # atomic parameters in the specified cycles.'
    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    # 'the x, y and z parameters of the named atoms are refined in cycle
    # |n1|' -- per atom, so one named atom is a valid block.
    MIN_ATOMS = 1

    def __init__(self, shx, spline: list):
        """
        BLOC n1 n2 atomnames
        """
        super(BLOC, self).__init__(shx, spline)
        params, self.atoms = self._parse_line(spline)
        self.n1 = None
        self.n2 = None
        if len(params) > 0:
            self.n1 = params[0]
        if len(params) > 1:
            self.n2 = params[1]
        self.shx = shx


class FVAR:
    def __init__(self, number: int = 1, value: float = 0.0) -> None:
        """
        FVAR osf[1] free variables
        """
        self.fvar_value: float = value  # value
        self.number: int = number  # occurence inside of FVAR instructions
        self.usage: int = 1

    def __str__(self) -> str:
        return str(float(self.fvar_value))

    def __repr__(self) -> str:
        return str(float(self.fvar_value))


class FVARs:
    def __init__(self, shx: Shelxfile) -> None:
        super(FVARs, self).__init__()
        self.fvars: list[FVAR] = []  # free variables
        self.shx = shx
        self._fvarline: int = 0

    def __iter__(self) -> Iterator[FVAR]:
        """
        Must be defined for __repr__() to work.
        """
        for x in self.fvars:
            yield x

    def __getitem__(self, item: int) -> float:
        # SHELXL counts fvars from 1 to x:
        item = abs(item) - 1
        return self.fvars[item].fvar_value

    def __setitem__(self, key: int, fvar_value: FVAR) -> None:
        self.fvars[key] = fvar_value

    def __len__(self) -> int:
        return len(self.fvars)

    def __str__(self) -> str:
        # returnes FVAR as list of FVAR instructions with seven numbers in one line
        lines = chunks(self.as_stringlist, 7)
        fvars = ['   '.join(i) for i in lines]
        fvars = ['FVAR   ' + i for i in fvars]
        return "\n".join(fvars)

    def __repr__(self) -> str:
        return str([x for x in self.fvars])

    @property
    def position(self) -> int:
        return self.shx._reslist.index(self)

    def set_free_variables(self, fvar: int, dummy_fvar: float = 0.5) -> None:
        """
        Inserts additional free variables according to the fvar number.
        """
        if fvar > 99:
            print('*** SHELXL allows only 99 free variables! ***')
            raise ParseParamError(debug=self.shx.debug, verbose=self.shx.verbose)
        varlen = len(self.fvars)
        difference = (abs(fvar) - varlen)
        if difference > 0:
            for n in range(int(difference)):
                fv = FVAR(varlen + n, dummy_fvar)
                self.fvars.append(fv)

    def append(self, fvar: FVAR) -> None:
        self.fvars.append(fvar)

    def set_fvar_usage(self, fvarnum: int, times: int = 1) -> None:
        """
        Incerements the usage count of a free variable by times.
        """
        fvarnum = abs(fvarnum)
        if len(self.fvars) >= abs(fvarnum):
            self.fvars[fvarnum - 1].usage += times
        elif fvarnum > 1 and (self.shx.debug or self.shx.verbose):
            print('*** Free variable {} is not defined but used! ***'.format(fvarnum))
            if self.shx.debug:
                raise ParseParamError(debug=self.shx.debug, verbose=self.shx.verbose)

    def get_fvar_usage(self, fvarnum: int) -> int:
        """
        Returns the usage (count) of a certain free variable.
        """
        try:
            usage = self.fvars[fvarnum - 1].usage
        except IndexError:
            return 0
        return usage

    def fvars_used(self) -> dict[int, int]:
        """
        Retruns a dictionary with the usage of all free variables.
        """
        used: dict[int, int] = {}
        for num, fv in enumerate(self.fvars):
            used[num + 1] = fv.usage
        return used

    @property
    def as_stringlist(self) -> list[str]:
        return [str(x.fvar_value) for x in self.fvars]


class CONF(Command, AtomReferencingCard):

    # 'If no atoms are specified, all possible torsion angles not
    # involving hydrogen are generated from the connectivity array.'
    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    # 'The named atoms define a chain of at least four atoms.'
    MIN_ATOMS = 4

    def __init__(self, shx, spline: list) -> None:
        """
        CONF atomnames max_d[1.9] max_a[170]

        Note the unusual order: the two numeric parameters follow the atom
        names rather than preceding them.
        """
        super(CONF, self).__init__(spline=spline, shx=shx)
        self.params, self.atoms = self._parse_line(spline)


class CONN(Command, AtomReferencingCard):

    # 'CONN without atom names changes the default value of bmax.'
    EMPTY_MEANS = AtomListSemantics.DIRECTIVE_WHEN_EMPTY

    # CONN sets a coordination limit for each named atom independently.
    MIN_ATOMS = 1

    def __init__(self, shx, spline: list) -> None:
        """
        CONN bmax[12] r[#] atomnames or CONN bmax[12]
        """
        super(CONN, self).__init__(shx, spline)
        self.params, self.atoms = self._parse_line(spline)
        self.bmax = self.params[0] if self.params else 12


class REM(Command):

    def __init__(self, shx, spline: list) -> None:
        """
        Parses REM lines
        """
        super(REM, self).__init__(shx, spline)


class BIND(Command, AtomReferencingCard):

    #: ``BIND m n`` links two PARTs and names no atoms; that form is a
    #: different instruction from ``BIND atom1 atom2``.
    EMPTY_MEANS = AtomListSemantics.DIRECTIVE_WHEN_EMPTY
    ATOM_GROUPING = AtomGrouping.PAIRS
    MIN_ATOMS = 2

    def __init__(self, shx, spline: list) -> None:
        """
        BIND atom1 atom2
        BIND m n
        """
        super(BIND, self).__init__(shx, spline)
        self.parts, self.atoms = self._parse_line(spline)


class BOND(Command, AtomReferencingCard):

    # 'A BOND instruction with no parameters outputs bond lengths ...
    # for all bonds in the connectivity table.'
    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    def __init__(self, shx, spline: list) -> None:
        """
        BOND atomnames
        """
        super(BOND, self).__init__(shx, spline)
        _, self.atoms = self._parse_line(spline)


class DISP(Command):
    """
    DISP E f' f"[#] mu[#]
    """

    def __init__(self, shx, spline: list) -> None:
        super(DISP, self).__init__(shx, spline)
        self.element, self.parameter = self._parse_line(spline)


class Restraints:
    """
    Base class for the list of restraints.
    """

    def __init__(self) -> None:
        """
        """
        self._restraints: list[Restraint] = []

    def append(self, restr: Restraint) -> None:
        self._restraints.append(restr)

    def remove(self, restr: Restraint) -> None:
        """Remove *restr* from the collection and from ``_reslist``.

        The atoms it referenced are untouched: see
        :meth:`Restraint.delete`, which this mirrors, and plan rule D-9b.
        """
        try:
            self._restraints.remove(restr)
        except ValueError:
            return
        try:
            restr.shx.remove_from_reslist(restr)
        except ValueError:
            pass

    def __len__(self) -> int:
        return len(self._restraints)

    def __iter__(self) -> Iterator[Restraint]:
        x: Restraint
        for x in self._restraints:
            yield x

    def __getitem__(self, item: int) -> Restraint:
        return self._restraints[item]

    def __repr__(self) -> str:
        if self._restraints:
            return "\n".join([str(x) for x in self._restraints])
        else:
            return 'No Restraints in file.'


class DEFS(Restraint):

    #: ``DEFS sd sf su ss maxsof`` sets default esds for the restraints
    #: that follow it.  It names no atoms, ever.
    EMPTY_MEANS = AtomListSemantics.NEVER_NAMES_ATOMS

    def __init__(self, shx, spline: list):
        """
        DEFS sd[0.02] sf[0.1] su[0.01] ss[0.04] maxsof[1]
        Changes the *default* effective standard deviations for the following
        DFIX, SAME, SADI, CHIV, FLAT, DELU and SIMU restraints.
        """
        super(DEFS, self).__init__(shx, spline)
        self.sf = 0.1
        self.su = 0.01
        self.ss = 0.04
        self.maxsof = 1
        self.sd = 0.02
        self.active = True
        p, _ = self._parse_line(spline)
        if _:
            raise ParseParamError(debug=shx.debug, verbose=shx.verbose)
        if len(p) > 0:
            self.sd = p[0]
        if len(p) > 1:
            self.sf = p[1]
        if len(p) > 2:
            self.su = p[2]
        if len(p) > 3:
            self.ss = p[3]
        if len(p) > 4:
            self.maxsof = p[4]

    @property
    def all(self):
        return self.sd, self.sf, self.su, self.ss, self.maxsof


class NCSY(Restraint):
    """
    NCSY DN sd[0.1] su[0.05] atoms
    """

    #: Restraints are generated per atom pair found via the connectivity
    #: table, so a single named atom is already meaningful.
    MIN_ATOMS = 1

    def __init__(self, shx, spline: list):
        super(NCSY, self).__init__(shx, spline)
        self.sd = 0.1
        self.su = 0.05
        self.DN = None
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.DN = p[0]
        if len(p) > 1:
            self.sd = p[1]
        if len(p) > 2:
            self.su = p[2]
        if not self.DN:
            raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)


class ISOR(Restraint):

    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    # 'The named atoms are restrained ... so that their Uij components
    # approximate to isotropic behavior' -- each on its own.
    MIN_ATOMS = 1

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        ISOR s[0.1] st[0.2] atomnames
        """
        super(ISOR, self).__init__(shx, spline)
        self.s = 0.1
        self.st = 0.2
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s = p[0]
        if len(p) > 1:
            self.st = p[1]


class FLAT(Restraint):
    """
    FLAT s[0.1] four or more atoms
    """

    #: The manual requires "four or more atoms": the restraint works by
    #: forcing tetrahedra through them to have zero volume.
    MIN_ATOMS = 4

    def __init__(self, shx, spline: list):
        super(FLAT, self).__init__(shx, spline)
        self.s = 0.1
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s = p[0]
        # TODO: Have to resolve ranges first:
        # if len(self.atoms) < 4:
        #    raise ParseParamError


class BUMP(Restraint):
    """
    'Anti-bumping' restraints are generated automatically for all distances involving
    two non-bonded C, N, O and S atoms (based on the SFAC type) that are shorter than
    the expected shortest non-bonded distances, allowing for the possibility of hydrogen bonds.
    """

    #: ``BUMP s`` takes an esd and nothing else: there is no atom list in
    #: the grammar, so it must never be judged against a minimum count.
    EMPTY_MEANS = AtomListSemantics.NEVER_NAMES_ATOMS

    def __init__(self, shx, spline):
        """
        BUMP s [0.02]
        """
        super(BUMP, self).__init__(shx, spline)
        self.s = 0.02
        p, _ = self._parse_line(spline)
        if len(p) > 0:
            self.s = p[0]
        if _:
            raise ParseParamError(debug=shx.debug, verbose=shx.verbose)


class DFIX(Restraint):

    ATOM_GROUPING = AtomGrouping.PAIRS

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        DFIX d s[0.02] atom pairs
        """
        super(DFIX, self).__init__(shx, spline)
        self.s = 0.02
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.d = p[0]
        if len(p) > 1:
            self.s = p[1]
        self._paircheck()
        if not self.d:
            raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)
        if (self.shx.debug or self.shx.verbose) and 0.0001 < self.d <= self.s:
            print('*** WRONG ODER of INSTRUCTIONS. d is smaller than s ***')
            print("{}".format(self.textline))


class DANG(Restraint):

    ATOM_GROUPING = AtomGrouping.PAIRS

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        DANG d s[0.04] atom pairs
        """
        super(DANG, self).__init__(shx, spline)
        self.s = 0.04
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.d = p[0]
        if len(p) > 1:
            self.s = p[1]
        self._paircheck()
        if not self.d:
            raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)
        if 0.0001 < self.d <= self.s:  # Raise exception if d is smaller than s
            raise ParseOrderError(debug=shx.debug, verbose=shx.verbose)


class SADI(Restraint):

    ATOM_GROUPING = AtomGrouping.PAIRS
    # A bare SADI asks SHELXL to write the SAME-derived restraints
    # after END; it is not a restraint on 'all atoms'.
    EMPTY_MEANS = AtomListSemantics.DIRECTIVE_WHEN_EMPTY

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        SADI s[0.02] pairs of atoms
        Instructions with only two atoms are ignored by SHELXL: SADI C3 C4
        SADI_3 C3 C4 C3_4 C4_4 creates SADI C3_3 C4_3  C3_4 C4_4
        SADI_CCF3 C3 C4 C3_4 C4_4 creates SADI C3_1 C4_1  C3_2 C4_2  C3_4 C4_4 if there are residues 1, 2 and 4
        """
        super(SADI, self).__init__(shx, spline)
        self.s = 0.02
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s = p[0]
        self._paircheck()


class SAME(Restraint):

    #: ``SAME_<class>`` behaves differently from plain ``SAME``; the
    #: instance property below picks the right one.
    ATOM_GROUPING = AtomGrouping.SAME_FOLLOWING_ATOMS

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        SAME s1[0.02] s2[0.04] atomnames
        """
        super(SAME, self).__init__(shx, spline)
        self.s1 = 0.02
        self.s2 = 0.04
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s1 = p[0]
        if len(p) > 1:
            self.s2 = p[1]

    @property
    def atom_grouping(self) -> AtomGrouping:
        """Which of the two ``SAME`` modes this instance uses.

        ``SAME_<class>`` "no longer uses the following atoms but is
        applied to all residues with the name XYZ", whereas plain ``SAME``
        and ``SAME_<n>`` are matched against the atoms that follow the
        instruction in the file.
        """
        if self.residue_class:
            return AtomGrouping.SAME_RESIDUE_CLASS
        return AtomGrouping.SAME_FOLLOWING_ATOMS


class RIGU(Restraint):

    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        RIGU s1[0.004] s2[0.004] atomnames
        """
        super(RIGU, self).__init__(shx, spline)
        self.s1 = 0.004
        self.s2 = 0.004
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s1 = p[0]
        if len(p) > 1:
            self.s2 = p[1]


class SIMU(Restraint):

    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        SIMU s[0.04] st[0.08] dmax[2.0] atomnames
        """
        super(SIMU, self).__init__(shx, spline)
        self.s = 0.04
        self.st = 0.08
        self.dmax = 2.0
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s = p[0]
        if len(p) > 1:
            self.st = p[1]
        if len(p) > 2:
            self.dmax = p[2]


class DELU(Restraint):

    EMPTY_MEANS = AtomListSemantics.GLOBAL_WHEN_EMPTY

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        DELU s1[0.01] s2[0.01] atomnames
        """
        super(DELU, self).__init__(shx, spline)
        self.s1 = 0.01
        self.s2 = 0.01
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.s1 = p[0]
        if len(p) > 1:
            self.s2 = p[1]


class CHIV(Restraint):

    # Each named atom gets its own chiral-volume restraint.
    MIN_ATOMS = 1

    def __init__(self, shx: Shelxfile, spline: list[str]):
        """
        CHIV V[0] s[0.1] atomnames
        """
        super(CHIV, self).__init__(shx, spline)
        self.s = 0.1
        self.V = 0.0
        p, self.atoms = self._parse_line(spline)
        if len(p) > 0:
            self.V = p[0]
        if len(p) > 1:
            self.s = p[1]


class EADP(Restraint):
    """
    EADP atomnames
    """

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        super(EADP, self).__init__(shx, spline)
        _, self.atoms = self._parse_line(spline)


class EXYZ(Restraint):
    """
    EADP atomnames
    """

    def __init__(self, shx, spline: list) -> None:
        super(EXYZ, self).__init__(shx, spline)
        _, self.atoms = self._parse_line(spline)


class DAMP(Command):
    """
    DAMP damp[0.7] limse[15]
    """

    def __init__(self, shx, spline: list):
        super(DAMP, self).__init__(shx, spline)
        values, _ = self._parse_line(spline, intnums=False)
        self.damp, self.limse = 0, 0
        if len(values) > 0:
            self.damp = values[0]
        if len(values) > 1:
            self.damp, self.limse = values

    def __repr__(self) -> str:
        if self.limse == 0:
            return "DAMP  {:,g}".format(self.damp)
        else:
            return "DAMP  {:,g} {:,g}".format(self.damp, self.limse)


class HFIX(Command, AtomReferencingCard):

    # HFIX must name the atoms it adds hydrogens to.
    MIN_ATOMS = 1

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        HFIX mn U[#] d[#] atomnames
        """
        super(HFIX, self).__init__(shx, spline)
        self.params, self.atoms = self._parse_line(spline, intnums=True)

    def __repr__(self):
        return f"HFIX {' '.join([str(x) for x in self.params]) if self.params else ''} " \
               f"{' '.join(self.atoms) if self.atoms else ''}"


class HKLF(Command):

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        HKLF N[0] S[1] r11...r33[1 0 0 0 1 0 0 0 1] sm[1] m[0]
        """
        super(HKLF, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.n = 0
        self.s = 1
        self.matrix = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        self.sm = 1
        self.m = 0
        if len(p) > 0:
            self.n = int(p[0])
        if len(p) > 1:
            self.s = p[1]
        if len(p) > 10:
            self.matrix = p[3:11]
        if len(p) > 11:
            self.sm = p[12]
        if len(p) > 12:
            self.m = p[13]

    def __repr__(self) -> str:
        return "HKLF {:,g} {:,g}  {}  {:,g} {:,g}".format(self.n, self.s, ' '.join([str(i) for i in self.matrix]),
                                                          self.sm, self.m)


class SUMP(Command):
    """
    SUMP for linear equation eypressions with free variables.
    SUMP c sigma c1 m1 c2 m2 ...
    """

    def __init__(self, shx, spline: list):
        super(SUMP, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.c = p.pop(0)
        self.sigma = p.pop(0)
        # this is to have integer free variables
        _fvars: list[int] = [int(x) for x in p[1::2]]
        _times: list[int | float] = [x for x in p[0::2]]
        self.fvars: list[list[int | float]] = [[x, y] for x, y in zip(_times, _fvars)]

    def __getitem__(self, item: int) -> list[int] | list[float]:
        return self.fvars[item]


class SWAT(Command):
    """
    SWAT g[0] U[2]
    Allows two variables g and U to be refined in order to model diffuse solvent
    """

    def __init__(self, shx: Shelxfile, spline: list[str]):
        super().__init__(shx, spline)
        p, _ = self._parse_line(spline)
        if len(p) > 1:
            self.g = p.pop(0)
            self.U = p.pop(0)


class LATT(Command):
    lattdict = {1: [],  # Primitive
                2: [SymmetryElement(['0.5', '0.5', '0.5'])],  # I-centered
                3: [SymmetryElement(['1/3', '2/3', '2/3']),  # Rhombohedral
                    SymmetryElement(['2/3', '1/3', '1/3'])],
                4: [SymmetryElement(['0.0', '0.5', '0.5']),  # F-centered
                    SymmetryElement(['0.5', '0.0', '0.5']),
                    SymmetryElement(['0.5', '0.5', '0.0'])],
                5: [SymmetryElement(['0.0', '0.5', '0.5'])],  # A-centered
                6: [SymmetryElement(['0.5', '0.0', '0.5'])],  # B-centered
                7: [SymmetryElement(['0.5', '0.5', '0.0'])]}  # C-centered

    lattint_to_str = {1: 'P', 2: 'I', 3: 'R', 4: 'F', 5: 'A', 6: 'B', 7: 'C'}

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        LATT N[1]
        """
        super(LATT, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self.centric = False
        try:
            self.N = int(p[0])
        except ValueError:
            self.N = -1
        self.N_str = self.lattint_to_str[abs(self.N)]
        if self.N > 0:  # centrosymmetric space group:
            self.centric = True
        self.latt_ops = LATT.lattdict[abs(self.N)]


class SYMM(Command):

    def __init__(self, shx, spline: list):
        """
        SYMM symmetry operation
        """
        super(SYMM, self).__init__(shx, spline)
        self.symmcard = self._parse_line(spline)

    def _parse_line(self, spline: list, intnums: bool = False) -> list:
        symmcard = ''.join(spline[1:]).split(',')  # removes whitespace
        return symmcard

    def _as_str(self) -> str:
        return "SYMM  " + ", ".join(self.symmcard)

    def __repr__(self) -> str:
        return self._as_str()

    def __str__(self) -> str:
        return self._as_str()


class SymmCards:
    """
    Contains the list of SYMM cards
    """

    def __init__(self, shx: Shelxfile) -> None:
        self.shx = shx
        self._symmcards: list[SymmetryElement] = [SymmetryElement(['X', 'Y', 'Z'])]
        self.latt_ops: list[SymmetryElement] = []

    def _as_str(self) -> str:
        return "\n".join([str(x) for x in self._symmcards])

    def __repr__(self) -> str:
        return self._as_str()

    def __str__(self) -> str:
        return self._as_str()

    def __len__(self) -> int:
        return len(self._symmcards)

    def __getitem__(self, item: int) -> SymmetryElement:
        return self._symmcards[item]

    def __iter__(self) -> Iterator[SymmetryElement]:
        for x in self._symmcards:
            yield x

    def append(self, symm_data: list[str]) -> None:
        """
        Add the content of a Shelxl SYMM command to generate the appropriate SymmetryElement instance.
        :param symm_data: list of strings. eg.['1/2+X', '1/2+Y', '1/2+Z']
        :return: None
        """
        latt = self.shx.latt
        if latt is None:
            raise AttributeError('latt')
        self._append_with_centring(SymmetryElement(symm_data))
        if latt.centric:
            self._append_with_centring(SymmetryElement(symm_data, centric=True))

    def add_lattice(self) -> None:
        """
        Adds the operators which follow from LATT alone: the lattice centring of the identity and,
        for centrosymmetric structures, the inversion with its centring.
        """
        latt = self.shx.latt
        if latt is None:
            raise AttributeError('latt')
        self._add_centring(self._symmcards[0])
        if latt.centric:
            self.set_centric(True)

    def _append_with_centring(self, symm: SymmetryElement) -> None:
        self._symmcards.append(symm)
        self._add_centring(symm)

    def _add_centring(self, symm: SymmetryElement) -> None:
        latt = self.shx.latt
        if latt is None:
            raise AttributeError('latt')
        for centring in latt.latt_ops:
            centred = symm.apply_latt_symm(centring)
            if centred not in self._symmcards:
                self._symmcards.append(centred)

    def set_centric(self, value: bool) -> None:
        """
        Defines whether the instance represents a centrosymmetric structure and adds or removes the
        inversion-related SymmetryElements accordingly.
        """
        latt = self.shx.latt
        if latt is None:
            raise AttributeError('latt')
        latt.centric = value
        self._symmcards = [x for x in self._symmcards if not x.centric]
        if value:
            self._symmcards += [SymmetryElement(x.to_shelxl().split(','), centric=True) for x in self._symmcards]

    def set_latt_ops(self, lattops: list[SymmetryElement]) -> None:
        """
        Adds lattice operations. If called before adding SYMM commands, the appropriate lattice operations are used
        automatically to generate further SymmetryElements.
        :param lattops: list of SymmetryElement instances.
        """
        self.latt_ops = lattops


class LSCycles(Command):
    def __init__(self, shx, spline: list):
        """
        L.S. nls[0] nrf[0] nextra[0]
        #TODO: support nls parameter
        If nrf is positive, it is the number of these cycles that should be performed before applying ANIS.
        Negative nrf indicates which reflections should be ignored during the refinement but used instead for
        the calculation of free R-factors in the final structure factor summation.
        nextra is the number of additional parameters that were derived from the data when 'squeezing' the
        structure etc.
        """
        super(LSCycles, self).__init__(shx, spline)
        p, _ = self._parse_line(spline)
        self._shx = shx
        self.cgls = False
        self._cycles = 0
        self._nrf = ''
        self._nextra = ''
        try:
            self._cycles = int(p[0])
        except (IndexError, NameError, ValueError):
            raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)
        try:
            self._nrf = int(p[1])
        except IndexError:
            pass
        try:
            self._nextra = int(p[2])
        except IndexError:
            pass
        if spline[0].upper() == 'CGLS':
            self.cgls = True

    @property
    def number(self):
        return self._cycles

    @number.setter
    def number(self, n: int) -> None:
        self._cycles = int(n)
        self.__init__(self._shx, self._as_str().split())

    def set_refine_cycles(self, number: int) -> None:
        """
        Sets the number of refinement cycles for the current res file.
        """
        self.number = int(number)

    @property
    def text(self) -> str:
        """
        'CGLS 10 2 '
        """
        return self.__repr__()

    def __iter__(self) -> Iterator[str]:
        for x in self.__repr__().split():
            yield x

    def _as_str(self) -> str:
        return '{} {} {} {}'.format('CGLS' if self.cgls else 'L.S.', self._cycles,
                                    self._nrf if self._nrf else '', self._nextra if self._nextra else '').strip()

    def __repr__(self) -> str:
        return self._as_str()


class SFACTable:
    #: Field order of the explicit form: *"SFAC E a1 b1 a2 b2 a3 b3 a4 b4
    #: c f' f" mu r wt"*.
    FULL_FIELDS = ('element', 'a1', 'b1', 'a2', 'b2', 'a3', 'b3', 'a4', 'b4',
                   'c', 'fprime', 'fdprime', 'mu', 'r', 'wt')

    def __init__(self, shx: Shelxfile) -> None:
        """
        Holds the information of SFAC instructions. Either with default values and only elements
        SFAC elements
        or as explicit scattering factor in the form of an exponential series, followed by real and
        imaginary dispersion terms, linear absorption coefficient, covalent radius and atomic weight.

        SFAC elements  or  SFAC E a1 b1 a2 b2 a3 b3 a4 b4 c f' f" mu r wt
        """
        self.sfac_table: list[dict[str, str | None]] = []
        self.shx = shx
        self.elements_list: list[str] = []

    def __iter__(self) -> Iterator[str]:
        for x in self.sfac_table:
            element = x['element']
            if element is not None:
                yield element.capitalize()

    def __repr__(self) -> str:
        """Regenerate the ``SFAC`` instruction(s).

        Every entry is emitted, duplicates included: ``SFAC ... Cl CL``
        defines *two* scattering-factor slots, and the ``UNIT`` numbers
        and every atom's sfac index are positional.  Collapsing them
        would silently renumber the whole atom list.

        Entries given in the explicit form -- *"SFAC E a1 b1 a2 b2 a3 b3
        a4 b4 c f' f" mu r wt"* -- get a line of their own, since they
        cannot share one with plain element symbols.
        """
        lines: list[str] = []
        plain: list[str] = []
        for sf in self.sfac_table:
            element = sf['element']
            if element is None:
                continue
            if not self.is_exp(sf):
                plain.append(element.capitalize())
                continue
            if plain:
                lines.append(self._plain_sfac_line(plain))
                plain = []
            values = [sf.get(key) for key in self.FULL_FIELDS]
            lines.append('SFAC ' + ' '.join(str(v) for v in values if v is not None))
        if plain:
            lines.append(self._plain_sfac_line(plain))
        return '\n'.join(lines)

    @staticmethod
    def _plain_sfac_line(elements: list[str]) -> str:
        return f"SFAC {'  '.join(elements)}"

    def __getitem__(self, index: int) -> str:
        """
        Returns the n-th element in the sfac table, beginning with 1.
        """
        if index == 0:
            raise IndexError
        if index < 0:
            index = len(self.sfac_table) + index + 1
        element = self.sfac_table[index - 1]['element']
        if element is None:
            raise KeyError('element')
        return element.capitalize()

    def parse_element_line(self, spline: list[str]) -> None:
        """
        Adds a new SFAC card to the list of cards.
        """
        if not ''.join(spline[1:]).isalpha():  # joining, because space is not alphabetical
            # Excplicit with all values
            sfdic: dict[str, str | None] = {}
            for n, x in enumerate(self.FULL_FIELDS):
                if n == 0:
                    self.elements_list.append(spline[n + 1].upper())
                try:
                    sfdic[x] = spline[n + 1]
                except IndexError:
                    raise ParseNumError(debug=self.shx.debug, verbose=self.shx.verbose)
            self.sfac_table.append(sfdic)
        else:
            # Just the elements
            for x in spline[1:]:
                self.elements_list.append(x.upper())
                self.sfac_table.append({'element': x.upper()})

    def has_element(self, element: str) -> bool:
        return element.upper() in self.elements_list

    @staticmethod
    def is_exp(item: dict[str, str | None]) -> bool:
        return 'a1' in item

    def add_element(self, element: str) -> None:
        """
        Adds an element to the SFAC list.
        """
        if self.has_element(element):
            return
        self.elements_list.append(element.upper())
        self.sfac_table.append({'element': element.upper(), 'line_number': None})
        self.shx.unit.add_number(1.0)  # type: ignore

    def remove_element(self, element: str) -> None:
        del self.sfac_table[self.shx.elem2sfac(element.upper()) - 1]
        del self.elements_list[self.elements_list.index(element.upper())]


class UNIT(Command):
    values: list[int | float]

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        """
        UNIT n1 n2 ...
        """
        super(UNIT, self).__init__(shx, spline)
        self.values, _ = self._parse_line(spline)

    def add_number(self, number: float) -> None:
        self.values.append(number)

    def __iter__(self):
        yield [x for x in self.values]

    def __repr__(self) -> str:
        return "UNIT " + "  ".join(["{:,g}".format(x) for x in self.values])

    def __str__(self) -> str:
        return self.__repr__()

    def __setitem__(self, key: int, value: int | float) -> None:
        self.values[key] = value

    def __getitem__(self, item: int) -> int | float:
        return self.values[item]

    def __add__(self, other: int | float) -> None:
        self.values.append(other)


class BASF(Command):
    """
    BASF scale factors
    BASF can occour in multiple lines.
    """
    scale_factors: list[int | float]

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        super(BASF, self).__init__(shx, spline)
        self.scale_factors, _ = self._parse_line(spline)

    def __iter__(self):
        yield self.scale_factors


class TWIN(Command):

    def __init__(self, shx, spline: list):
        """
        TWIN 3x3 matrix [-1 0 0 0 -1 0 0 0 -1] N[2]
        +N     -N  m = |N|
        m-1 to 2m-1
        m-1   (2*abs(m)/2)-1
        """
        super(TWIN, self).__init__(shx, spline)
        self.matrix = [-1, 0, 0, 0, -1, 0, 0, 0, -1]
        self.allowed_N = 2
        self.n_value = 2
        if len(spline) > 1:
            p, _ = self._parse_line(spline, intnums=False)
            if len(p) == 9:
                self.matrix = p
            elif len(p) == 10:
                self.matrix = p[:9]
                self.n_value = int(p[9])
            else:
                raise ParseNumError("*** Check TWIN instruction. ***")
        m = abs(self.n_value) / 2
        if self.n_value > 0:
            self.allowed_N = abs(self.n_value) - 1
        else:
            self.allowed_N = (2 * m) - 1


class WGHT(Command):

    def __init__(self, shx, spline: list):
        """
        The weighting scheme is defined as follows:
        w = q / [ σ²(Fo²) + (a*P)² + b*P + d + e*sin(θ)/$lambda; ]

        WGHT a[0.1] b[0] c[0] d[0] e[0] f[.33333]
        Usually only 'WGHT a b' is used
        """
        super(WGHT, self).__init__(shx, spline)
        self.shx = shx
        self.a = 0.1
        self.b = 0.0
        self.c = 0.0
        self.d = 0.0
        self.e = 0.0
        self.f = 0.33333
        p, _ = self._parse_line(spline)
        if len(p) > 0:
            self.a = p[0]
        if len(p) > 1:
            self.b = p[1]
        if len(p) > 2:
            self.c = p[2]
        if len(p) > 3:
            self.d = p[3]
        if len(p) > 4:
            self.e = p[4]
        if len(p) > 5:
            self.f = p[5]

    def _as_string(self):
        wght = 'WGHT   {} {}'.format(self.a, self.b)
        # It is very unlikely that someone changes other parameter than a and b:
        if (self.c + self.d + self.e + self.f) != 0.33333:
            wght += ' {} {} {} {}'.format(self.c, self.d, self.e, self.f)
        return wght

    def difference(self) -> list[float]:
        """
        Returns a list with the weight differences of the parameters a and b.
        """
        try:
            wght = self.shx.wght
            wght_suggested = self.shx.wght_suggested
            if wght is None or wght_suggested is None:
                raise AttributeError
            adiff = abs(wght.a - wght_suggested.a)
            bdiff = abs(wght.b - wght_suggested.b)
        except AttributeError:
            print("No suggested weighting scheme found. Unable to proceed.")
            return [0.0, 0.0]
        return [round(adiff, 3), round(bdiff, 3)]

    def __repr__(self) -> str:
        return self._as_string()

    def __str__(self) -> str:
        return self._as_string()


class BEDE(Command):
    """
    BEDE name1 name2 d a b1 b2 [!BOND! direction]

    Bond electron density instruction used with invariom/Hirshfeld-style
    non-spherical refinement (see .bodd files). ``a``, ``b1`` and ``b2`` are
    encoded like a SHELXL occupancy (``10*fvar + factor``); the raw encoded
    value is kept (for faithful round-trip), while ``a_value``, ``b1_value``
    and ``b2_value`` resolve them against ``shx.fvars``.
    """

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        super(BEDE, self).__init__(shx, spline)
        self.shx = shx
        self.name1: str = spline[1].upper()
        self.name2: str = spline[2].upper()
        self.d: float = float(spline[3])
        self.a: float = float(spline[4])
        self.b1: float = float(spline[5])
        self.b2: float = float(spline[6])
        # Optional trailing comment: '!BOND! direction'
        self.direction: str | None = None
        if len(spline) > 7:
            rest = spline[7:]
            if rest and rest[0].upper().strip('!') == 'BOND' and len(rest) > 1:
                self.direction = rest[1]

    @property
    def a_value(self) -> float:
        return resolve_fvar_encoded_value(self.a, self.shx)

    @property
    def b1_value(self) -> float:
        return resolve_fvar_encoded_value(self.b1, self.shx)

    @property
    def b2_value(self) -> float:
        return resolve_fvar_encoded_value(self.b2, self.shx)

    def _as_string(self) -> str:
        line = 'BEDE {:<6}{:<6}{:6.4f} {:>6} {:>6} {:>6}'.format(
            self.name1, self.name2, self.d, self.a, self.b1, self.b2)
        if self.direction:
            line += '  !BOND! {}'.format(self.direction)
        return line

    def __repr__(self) -> str:
        return self._as_string()

    def __str__(self) -> str:
        return self._as_string()


class LONE(Command):
    """
    LONE atomName code a b1 b2 d [angle]

    Lone-pair electron density instruction used with invariom/Hirshfeld-style
    non-spherical refinement (see .bodd files). ``a``, ``b1`` and ``b2`` are
    encoded like a SHELXL occupancy (``10*fvar + factor``); the raw encoded
    value is kept (for faithful round-trip), while ``a_value``, ``b1_value``
    and ``b2_value`` resolve them against ``shx.fvars``.
    """

    def __init__(self, shx: Shelxfile, spline: list[str]) -> None:
        super(LONE, self).__init__(shx, spline)
        self.shx = shx
        self.name: str = spline[1].upper()
        self.code: str = spline[2]
        self.a: float = float(spline[3])
        self.b1: float = float(spline[4])
        self.b2: float = float(spline[5])
        self.d: float = float(spline[6])
        self.angle: float | None = float(spline[7]) if len(spline) > 7 else None

    @property
    def a_value(self) -> float:
        return resolve_fvar_encoded_value(self.a, self.shx)

    @property
    def b1_value(self) -> float:
        return resolve_fvar_encoded_value(self.b1, self.shx)

    @property
    def b2_value(self) -> float:
        return resolve_fvar_encoded_value(self.b2, self.shx)

    def _as_string(self) -> str:
        line = 'LONE {} {:<6}{:>6} {:>6} {:>6} {:6.4f}'.format(
            self.code, self.name, self.a, self.b1, self.b2, self.d)
        if self.angle is not None:
            line += ' {:6.2f}'.format(self.angle)
        return line

    def __repr__(self) -> str:
        return self._as_string()

    def __str__(self) -> str:
        return self._as_string()
