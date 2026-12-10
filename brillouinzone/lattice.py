"""Crystal lattices read from .cif files.

Conventions used everywhere in the package
------------------------------------------
* Vectors are stored as rows: ``A[i]`` is the i-th real-space primitive vector,
  ``B[i]`` the i-th reciprocal vector. A point given in fractional coordinates
  ``f`` (shape (..., 3)) has Cartesian coordinates ``f @ A`` (or ``f @ B``).
* ``A @ B.T == 2*pi*identity``: reciprocal vectors include the factor 2*pi, so
  wavevectors are in inverse Angstrom with the 2*pi included (same as pymatgen's
  ``lattice.reciprocal_lattice``).
* The Cartesian frame is the frame of pymatgen's *conventional standard*
  structure (for hexagonal and rhombohedral crystals: c along z, nearest
  in-plane neighbour along x). The primitive vectors are expressed in that same
  frame. See CHANGES.md (C2) for why the primitive standard structure is not used.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np

TWO_PI = 2.0 * np.pi


class BravaisLattice:
    """A Bravais lattice given by its real-space primitive vectors (rows of ``A``).

    This is the object every other part of the package works with. It knows its
    reciprocal lattice and its first Brillouin zone, and it can be transformed
    (supercell, deformation, change of basis) into a new ``BravaisLattice``.
    """

    def __init__(self, A, name: str = ""):
        A = np.array(A, dtype=float)
        if A.shape != (3, 3):
            raise ValueError("A must be a 3x3 matrix whose rows are lattice vectors")
        if abs(np.linalg.det(A)) < 1e-10:
            raise ValueError("lattice vectors are linearly dependent")
        self.A = A
        self.name = name
        self._bz = None

    # ------------------------------------------------------------------ basics
    @property
    def B(self) -> np.ndarray:
        """Reciprocal primitive vectors as rows, with the 2*pi factor."""
        return TWO_PI * np.linalg.inv(self.A).T

    @property
    def volume(self) -> float:
        """Real-space cell volume (Angstrom^3)."""
        return abs(np.linalg.det(self.A))

    @property
    def bz_volume(self) -> float:
        """Brillouin zone volume (Angstrom^-3), equal to (2 pi)^3 / volume."""
        return abs(np.linalg.det(self.B))

    @property
    def bz(self):
        """The first Brillouin zone (computed once, then cached)."""
        if self._bz is None:
            from .zone import BrillouinZone
            self._bz = BrillouinZone(self.B)
        return self._bz

    def to_cartesian(self, n) -> np.ndarray:
        """Integer (or fractional) coordinates in the primitive basis -> Cartesian R."""
        return np.asarray(n, dtype=float) @ self.A

    def to_fractional(self, r) -> np.ndarray:
        """Cartesian real-space positions -> coordinates in the primitive basis."""
        return np.asarray(r, dtype=float) @ np.linalg.inv(self.A)

    # --------------------------------------------------------- lattice vectors
    def lattice_vectors(self, max_length: float):
        """All lattice vectors R with 0 < |R| <= max_length.

        Returns ``(n, R)``: integer coordinates (k, 3) and Cartesian vectors
        (k, 3), sorted by length.
        """
        A_red = _lll(self.A)
        # integer search box in the reduced basis, large enough for max_length
        inv = np.linalg.inv(A_red)
        nmax = np.ceil(max_length * np.linalg.norm(inv, axis=0)).astype(int) + 1
        rng = [np.arange(-m, m + 1) for m in nmax]
        grid = np.array(np.meshgrid(*rng, indexing="ij")).reshape(3, -1).T
        R = grid @ A_red
        length = np.linalg.norm(R, axis=1)
        keep = (length > 1e-9) & (length <= max_length + 1e-9)
        R = R[keep]
        n = np.rint(self.to_fractional(R)).astype(int)
        order = np.lexsort((R[:, 0], R[:, 1], R[:, 2], np.round(length[keep], 6)))
        return n[order], R[order]

    def shells(self, max_length: float, decimals: int = 4):
        """Group lattice vectors by length into neighbour shells.

        Returns a list of ``Shell`` objects, shortest first. Shell 1 is the
        nearest-neighbour shell. Vectors of equal length are put in the same
        shell; if two symmetry-inequivalent sets happen to have the same length
        they end up together, so check ``Shell.vectors`` when it matters.
        """
        n, R = self.lattice_vectors(max_length)
        lengths = np.round(np.linalg.norm(R, axis=1), decimals)
        out = []
        for i, L in enumerate(np.unique(lengths)):
            sel = lengths == L
            out.append(Shell(index=i + 1, length=float(L), n=n[sel], vectors=R[sel]))
        return out

    # ---------------------------------------------------------- transformations
    def supercell(self, M, name: str = "") -> "BravaisLattice":
        """New lattice with primitive vectors ``M @ A`` (M integer, det(M) != 0).

        This is a change of periodicity: the new lattice is a sublattice of this
        one, its cell is |det M| times larger and its Brillouin zone |det M|
        times smaller.
        """
        M = np.asarray(M)
        if not np.allclose(M, np.rint(M)):
            raise ValueError("a supercell matrix must be integer")
        M = np.rint(M).astype(int)
        if round(abs(np.linalg.det(M))) == 0:
            raise ValueError("supercell matrix is singular")
        return BravaisLattice(M @ self.A, name=name or f"{self.name} supercell")

    def deformed(self, F, name: str = "") -> "BravaisLattice":
        """Lattice after a homogeneous deformation r -> F r (F is 3x3, Cartesian).

        Strain, rotation, shear... Every real-space vector is mapped by F, so
        reciprocal vectors are mapped by inv(F).T and the Brillouin zone
        deforms accordingly.
        """
        F = np.asarray(F, dtype=float)
        return BravaisLattice(self.A @ F.T, name=name or f"{self.name} deformed")

    def with_basis(self, U, name: str = "") -> "BravaisLattice":
        """Same lattice, different primitive vectors ``U @ A`` (U integer, det = +-1)."""
        U = np.rint(np.asarray(U)).astype(int)
        if round(abs(np.linalg.det(U))) != 1:
            raise ValueError("a change of basis must be unimodular (det = +-1)")
        return BravaisLattice(U @ self.A, name=name or self.name)

    def is_sublattice_of(self, other: "BravaisLattice") -> bool:
        """True if every vector of this lattice is a vector of ``other``."""
        n = other.to_fractional(self.A)
        return bool(np.allclose(n, np.rint(n), atol=1e-6))

    def __repr__(self):
        return f"BravaisLattice({self.name!r}, volume={self.volume:.4f} A^3)"


@dataclass
class Shell:
    """A neighbour shell: all lattice vectors of the same length."""
    index: int
    length: float
    n: np.ndarray = field(repr=False)       # integer coordinates in the primitive basis
    vectors: np.ndarray = field(repr=False)  # Cartesian vectors (Angstrom)

    @property
    def size(self) -> int:
        return len(self.n)


class Crystal:
    """A crystal read from a .cif file.

    Attributes
    ----------
    structure : pymatgen ``Structure`` (conventional standard cell)
    lattice   : ``BravaisLattice`` of the primitive cell, in the conventional frame
    conventional : ``BravaisLattice`` of the conventional cell (same frame)
    spacegroup : Hermann-Mauguin symbol, e.g. 'R-3m'
    """

    def __init__(self, structure, name: str = "", symprec: float = 0.01):
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

        sga = SpacegroupAnalyzer(structure, symprec=symprec)
        conv = sga.get_conventional_standard_structure()
        prim = conv.get_primitive_structure()   # keeps the conventional frame
        self.structure = conv
        self.primitive_structure = prim
        self.spacegroup = sga.get_space_group_symbol()
        self.formula = conv.composition.reduced_formula
        self.name = name or self.formula
        A = _lll(prim.lattice.matrix)
        A = _right_handed(A)
        self.lattice = BravaisLattice(A, name=self.name)
        self.conventional = BravaisLattice(conv.lattice.matrix, name=f"{self.name} (conventional)")

    @classmethod
    def from_cif(cls, path, name: str = "", symprec: float = 0.01) -> "Crystal":
        from pymatgen.core import Structure

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")   # pymatgen warns about rounding in many MP files
            s = Structure.from_file(str(path))
        return cls(s, name=name, symprec=symprec)

    @property
    def n_atoms_primitive(self) -> int:
        return len(self.primitive_structure)

    def summary(self) -> str:
        a, b, c = self.structure.lattice.abc
        al, be, ga = self.structure.lattice.angles
        return (f"{self.name} ({self.formula}), space group {self.spacegroup}\n"
                f"  conventional cell: a={a:.4f} b={b:.4f} c={c:.4f} A, "
                f"angles {al:.2f} {be:.2f} {ga:.2f} deg, {len(self.structure)} atoms\n"
                f"  primitive cell: {self.n_atoms_primitive} atoms, volume {self.lattice.volume:.4f} A^3\n"
                f"  Brillouin zone volume {self.lattice.bz_volume:.4f} A^-3, "
                f"{len(self.lattice.bz.faces)} faces")

    def __repr__(self):
        return f"Crystal({self.name!r}, {self.spacegroup})"


# ----------------------------------------------------------------- helpers
def _lll(A) -> np.ndarray:
    """LLL-reduced basis of the lattice spanned by the rows of A (same lattice, shorter vectors)."""
    from pymatgen.core import Lattice

    return Lattice(A).get_lll_reduced_lattice().matrix.copy()


def _right_handed(A) -> np.ndarray:
    """Flip the last vector if needed so that det(A) > 0 (same lattice)."""
    A = np.array(A, dtype=float)
    if np.linalg.det(A) < 0:
        A[2] = -A[2]
    return A
