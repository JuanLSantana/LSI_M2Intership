"""Reconstruction of a band by a new periodicity, with gaps (Steps 1 to 5 of the design).

Design page: "Design: Fermi surface reconstruction with gaps" (21 December 2026),
approved by JLo for a first prototype on 28 December 2026. Change registry:
CHANGES.md R12, C18-C22.

The idea in one paragraph
-------------------------
When the crystal acquires a longer period, A' = M @ A with N = |det M|, the new
Brillouin zone is N times smaller. For a wavevector k of the new zone, the N
original Bloch states |k + Q_1>, ..., |k + Q_N> (Q_1 = 0) are coupled by the
order. Their energies are the eigenvalues of the N x N matrix

    H_ij(k) = epsilon(k + Q_i) delta_ij + (1 - delta_ij) Delta(k + Q_i, k + Q_j)

(Ashcroft and Mermin, chapter 9; Lin and Millis, Phys. Rev. B 72, 214506 (2005)).
With Delta = 0 the eigenvalues are just the N folded copies of epsilon, which is
what ``folding.fold`` already draws. With Delta != 0 gaps open where copies cross.

What is in this module
----------------------
Step 1  ``superlattice_from_ordering``  the new lattice from ordering vectors q
Step 2  ``ordering_vectors``            the N vectors Q_j, exactly, from M
Step 3  ``IsotropicGap``                the coupling (only the isotropic one for now)
Step 4  ``Reconstruction``              builds H(k), diagonalises it, once on a grid
Step 5  ``Reconstruction.fermi_surfaces``  one ``FermiSurface`` per band, from the stored grid

Conventions are those of the package (lattice.py): vectors are rows, k = f @ B,
B = 2 pi inv(A).T. Fractional coordinates of ordering vectors are kept as exact
fractions (integer numerators over a common denominator) so 1/3 is never rounded
(CHANGES.md C18).
"""
from __future__ import annotations

import fractions
import itertools
import math

import numpy as np
import skimage.measure

from .fermisurface import FermiSurface, move_faces_into_zone
from .lattice import BravaisLattice, _lll, _right_handed


# ============================================================ exact integer helpers
def _hermite_basis(rows) -> np.ndarray:
    """Basis (3 integer rows) of the lattice spanned by integer vectors ``rows``.

    Integer row reduction (the Hermite normal form, see H. Cohen, "A Course in
    Computational Algebraic Number Theory", 1993, section 2.4): for each column,
    use Euclid's algorithm between rows until a single row has a non-zero entry
    in that column. Only integer operations, so nothing is rounded.
    """
    m = [list(map(int, r)) for r in rows]
    basis = []
    for col in range(3):
        while True:
            nonzero = [r for r in m if r[col] != 0]
            if len(nonzero) <= 1:
                break
            pivot = min(nonzero, key=lambda r: abs(r[col]))
            new = []
            for r in m:
                if r is pivot or r[col] == 0:
                    new.append(r)
                else:
                    f = r[col] // pivot[col]
                    new.append([a - f * b for a, b in zip(r, pivot)])
            m = new
        nonzero = [r for r in m if r[col] != 0]
        if not nonzero:
            raise ValueError("the vectors do not span three dimensions")
        pivot = nonzero[0]
        if pivot[col] < 0:
            pivot = [-a for a in pivot]
        basis.append(pivot)
        m = [r for r in m if r[col] == 0 and any(r)]
    return np.array(basis, dtype=int)


def _adjugate(M) -> np.ndarray:
    """Integer adjugate of an integer 3x3 matrix: adj(M) = det(M) * inv(M), exactly."""
    M = [[int(x) for x in row] for row in np.asarray(M)]
    adj = np.zeros((3, 3), dtype=int)
    for i in range(3):
        for j in range(3):
            minor = [[M[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            adj[j, i] = (-1) ** (i + j) * (minor[0][0] * minor[1][1] - minor[0][1] * minor[1][0])
    return adj


def _integer_det(M) -> int:
    M = np.asarray(M, dtype=int)
    return int(round(np.linalg.det(M)))


def _supercell_matrix(lattice: BravaisLattice, superlattice: BravaisLattice) -> np.ndarray:
    """Integer M with superlattice.A = M @ lattice.A."""
    if not superlattice.is_sublattice_of(lattice):
        raise ValueError("the new lattice must be a sublattice (supercell) of the original one")
    return np.rint(lattice.to_fractional(superlattice.A)).astype(int)


def reduced_basis(lattice: BravaisLattice, name: str = "") -> BravaisLattice:
    """The same lattice with short, nearly orthogonal primitive vectors (LLL, right-handed).

    A supercell found by integer algebra can have long, skewed vectors (for
    example M = [[1, 0, 1], [0, 1, 2], [0, 0, 3]]). The lattice points are the
    same, but the fractional grid of the reciprocal basis becomes very skewed and
    marching cubes needs a much finer grid. Reducing the basis first fixes that
    (CHANGES.md C19).
    """
    return BravaisLattice(_right_handed(_lll(lattice.A)), name=name or lattice.name)


def _as_fractions(q) -> list[list[fractions.Fraction]]:
    """Ordering vectors as exact fractions. Floats are read with denominators up to 1000."""
    q = np.atleast_2d(np.asarray(q, dtype=object))
    out = []
    for row in q:
        if len(row) != 3:
            raise ValueError("each ordering vector needs three fractional coordinates")
        out.append([x if isinstance(x, fractions.Fraction)
                    else fractions.Fraction(x).limit_denominator(1000) for x in row])
    return out


# ============================================================ step 1: the new lattice
def superlattice_from_ordering(lattice: BravaisLattice, q, basis: BravaisLattice | None = None,
                               name: str = "") -> BravaisLattice:
    """Smallest lattice on which the ordering vectors ``q`` are reciprocal lattice vectors.

    Parameters
    ----------
    lattice : the lattice from the .cif file (``crystal.lattice``)
    q : one or more ordering vectors, in fractional coordinates of the reciprocal
        basis of ``basis``. Give them as fractions: ``fractions.Fraction(1, 3)``,
        or floats such as 1/3 (read with denominators up to 1000).
    basis : the lattice whose reciprocal basis ``q`` is written in. Default:
        ``lattice`` itself. Use ``crystal.conventional`` to write q in the usual
        hexagonal setting, e.g. q = (1/3, 1/3, 0) for the 120 degree order.

    How it works: a lattice vector R = n @ A belongs to the new lattice when
    q . R is a multiple of 2 pi for every q, i.e. when f . n is an integer, with
    f the fractional coordinates of q in ``lattice``'s own reciprocal basis. With L
    the common denominator of all f, every n with entries multiples of L passes,
    so the new lattice is spanned by L e1, L e2, L e3 and the n in [0, L)^3 that
    pass. ``_hermite_basis`` turns that list into three basis vectors M, and
    ``reduced_basis`` then picks short vectors for the same lattice.
    """
    qf = _as_fractions(q)
    if basis is not None and basis is not lattice:
        # q_cart = q_basis @ basis.B = q_basis @ inv(Mb).T @ lattice.B, with basis.A = Mb @ lattice.A
        Mb = _supercell_matrix(lattice, basis)
        adj, det = _adjugate(Mb), _integer_det(Mb)
        conv = adj.T                                       # inv(Mb).T = adj(Mb).T / det
        qf = [[sum(fractions.Fraction(int(conv[i, j]), det) * row[i] for i in range(3)) for j in range(3)]
              for row in qf]
    L = 1
    for row in qf:
        for x in row:
            L = L * x.denominator // math.gcd(L, x.denominator)
    gens = [[L, 0, 0], [0, L, 0], [0, 0, L]]
    for n in itertools.product(range(L), repeat=3):
        if any(n) and all(sum(x * ni for x, ni in zip(row, n)).denominator == 1 for row in qf):
            gens.append(list(n))
    M = _hermite_basis(gens)
    if _integer_det(M) < 0:
        M[2] = -M[2]                                       # right-handed, same lattice
    sl = lattice.supercell(M, name=name or f"{lattice.name} ordered, N = {abs(_integer_det(M))}")
    return reduced_basis(sl)


# ============================================================ step 2: the Q_j
class OrderingVectors:
    """The N vectors Q_j: reciprocal vectors of the new lattice, distinct modulo the original ones.

    Attributes
    ----------
    N : number of vectors, |det M|
    numerators : (N, 3) integers; Q_j in fractional coordinates of ``lattice.B``
                 is ``numerators[j] / N`` exactly
    fractional : (N, 3) floats, the same divided by N
    cartesian  : (N, 3) Q_j in inverse Angstrom
    Q_1 = 0 is always first. Each Q_j is the shortest of its equivalent vectors,
    only so that plots are readable (the physics does not depend on that choice).
    """

    def __init__(self, lattice: BravaisLattice, superlattice: BravaisLattice):
        M = _supercell_matrix(lattice, superlattice)
        D = abs(_integer_det(M))
        if D == 0:
            raise ValueError("singular supercell matrix")
        # reciprocal basis of the new lattice, in fractional coordinates of the old one:
        # rows of inv(M).T = adj(M).T / det(M), so integer numerators over |det|
        P = _adjugate(M).T * int(np.sign(_integer_det(M)))
        seen = {}
        for m in itertools.product(range(D), repeat=3):
            num = tuple(int(x) % D for x in np.asarray(m) @ P)
            seen.setdefault(num, num)
        nums = np.array(sorted(seen), dtype=int)
        if len(nums) != D:
            raise RuntimeError(f"found {len(nums)} ordering vectors, expected {D}")
        # shortest representative of each (shift by whole original reciprocal vectors)
        cart = (nums / D) @ lattice.B
        _, shift = lattice.bz.reduce(cart, return_n=True)
        nums = nums - D * shift
        order = np.lexsort(np.vstack([nums.T[::-1], np.abs(nums).sum(axis=1)]))
        self.lattice = lattice
        self.superlattice = superlattice
        self.M = M
        self.N = D
        self.numerators = nums[order]
        assert not np.any(self.numerators[0]), "Q_1 must be zero"

    @property
    def fractional(self) -> np.ndarray:
        return self.numerators / self.N

    @property
    def cartesian(self) -> np.ndarray:
        return self.fractional @ self.lattice.B

    def equivalent(self, a, b) -> bool:
        """True if two numerator vectors describe the same Q modulo the original reciprocal lattice."""
        return bool(np.all((np.asarray(a) - np.asarray(b)) % self.N == 0))

    def index_of(self, numerator) -> int:
        """Index j of the Q_j equivalent to ``numerator`` (over N)."""
        for j, nm in enumerate(self.numerators):
            if self.equivalent(nm, numerator):
                return j
        raise KeyError(numerator)

    def __len__(self):
        return self.N

    def __repr__(self):
        rows = ", ".join("(" + ", ".join(str(fractions.Fraction(int(x), self.N)) for x in nm) + ")"
                         for nm in self.numerators)
        return f"OrderingVectors(N={self.N}: {rows})"


def ordering_vectors(lattice: BravaisLattice, superlattice: BravaisLattice) -> OrderingVectors:
    """The N vectors Q_j of the new periodicity (see ``OrderingVectors``)."""
    return OrderingVectors(lattice, superlattice)


# ============================================================ step 3: the coupling
class IsotropicGap:
    """The same coupling Delta between every pair of coupled states, independent of k.

    Parameters
    ----------
    delta : the coupling, in the energy units of the dispersion (e.g. meV). It is
        the half-gap: where two copies cross, they split by 2 |delta|.
    q : optional ordering vectors (fractional coordinates of the *original*
        reciprocal basis, or of ``basis``). If given, only states that differ by
        +q or -q (modulo original reciprocal vectors) are coupled. If None (default),
        every pair is coupled. For the sqrt(3) x sqrt(3) order, both choices are
        the same (Q = {0, K, 2K} and 2K = -K).
    basis : the lattice ``q`` is written in, as in ``superlattice_from_ordering``.

    It is the first term (R = 0) of a k-dependent gap written as a sum over
    neighbour shells, the generalisation JLo proposed (CHANGES.md C20).
    """

    k_dependent = False

    def __init__(self, delta: float, q=None, basis: BravaisLattice | None = None):
        self.delta = float(delta)
        self.q = q
        self.basis = basis

    def pair_mask(self, Q: OrderingVectors) -> np.ndarray:
        """Boolean (N, N): which pairs (i, j), i != j, are coupled."""
        N = Q.N
        mask = ~np.eye(N, dtype=bool)
        if self.q is None:
            return mask
        # q in numerators over N of the original reciprocal basis
        qf = _as_fractions(self.q)
        if self.basis is not None and self.basis is not Q.lattice:
            Mb = _supercell_matrix(Q.lattice, self.basis)
            adj, det = _adjugate(Mb), _integer_det(Mb)
            qf = [[sum(fractions.Fraction(int(adj.T[i, j]), det) * row[i] for i in range(3)) for j in range(3)]
                  for row in qf]
        qnums = []
        for row in qf:
            num = [x * N for x in row]
            if any(v.denominator != 1 for v in num):
                raise ValueError("q is not a reciprocal vector of the new lattice")
            qnums.append(np.array([int(v) for v in num]))
        allowed = np.zeros((N, N), dtype=bool)
        for i, j in itertools.product(range(N), repeat=2):
            d = Q.numerators[i] - Q.numerators[j]
            allowed[i, j] = any(Q.equivalent(d, s * qn) for qn in qnums for s in (1, -1))
        return mask & allowed

    def offdiagonal(self, k, Q: OrderingVectors) -> np.ndarray:
        """(N, N) matrix of couplings (zero on the diagonal). Same for every k."""
        return self.delta * self.pair_mask(Q).astype(float)

    def __repr__(self):
        return f"IsotropicGap(delta={self.delta:g}" + ("" if self.q is None else f", q={self.q}") + ")"


# ============================================================ step 4: H and its bands
class Reconstruction:
    """The reconstructed bands of ``dispersion`` on ``superlattice`` with ``coupling``.

    Parameters
    ----------
    dispersion : the original band (``TightBinding`` on the .cif lattice, or any
        object with ``energy(k)``, ``velocity(k)`` and ``lattice``)
    superlattice : the new lattice, a sublattice of ``dispersion.lattice``
        (from ``lattice.supercell(M)`` or ``superlattice_from_ordering``)
    coupling : ``IsotropicGap(delta)``; ``IsotropicGap(0)`` gives the folded bands without gaps

    Attributes: ``lattice`` (= superlattice), ``parent_lattice``, ``Q`` (``OrderingVectors``),
    ``N``, ``n_bands`` (= N, spinless for now).
    """

    chunk = 50_000          # k points diagonalised at once (bounds memory)

    def __init__(self, dispersion, superlattice: BravaisLattice, coupling, name: str = ""):
        self.dispersion = dispersion
        self.parent_lattice = dispersion.lattice
        self.lattice = reduced_basis(superlattice)        # same lattice, short vectors (C19)
        self.coupling = coupling
        self.Q = ordering_vectors(self.parent_lattice, superlattice)
        self.N = self.Q.N
        self.n_bands = self.N
        self.name = name or f"{getattr(dispersion, 'name', '')} reconstructed (N = {self.N})"
        self._grid = None            # (resolution, energies) once on_grid has run

    # ---------------------------------------------------------------- H(k)
    def hamiltonian(self, k) -> np.ndarray:
        """H(k), shape (..., N, N), for k (..., 3) in inverse Angstrom.

        Diagonal: epsilon(k + Q_j). Off-diagonal: the coupling, upper triangle
        only, then copied as its conjugate transpose so H is always Hermitian
        (design section 1, condition 1).
        """
        k = np.asarray(k, dtype=float)
        Qc = self.Q.cartesian
        diag = self.dispersion.energy(k[..., None, :] + Qc)             # (..., N)
        off = np.asarray(self.coupling.offdiagonal(k, self.Q), dtype=complex)
        upper = np.triu(off, 1)
        off = upper + np.conj(np.swapaxes(upper, -1, -2))
        H = np.broadcast_to(off, k.shape[:-1] + (self.N, self.N)).copy()
        idx = np.arange(self.N)
        H[..., idx, idx] = diag
        return H

    def bands(self, k) -> np.ndarray:
        """Eigenvalues of H(k), ascending, shape (..., N). Band b is the b-th lowest."""
        k = np.asarray(k, dtype=float)
        flat = k.reshape(-1, 3)
        out = np.empty((len(flat), self.N))
        for s in range(0, len(flat), self.chunk):
            out[s:s + self.chunk] = np.linalg.eigvalsh(self.hamiltonian(flat[s:s + self.chunk]))
        return out.reshape(k.shape[:-1] + (self.N,))

    def eigh(self, k):
        """Eigenvalues (..., N) and eigenvectors (..., N, N) (columns) of H(k)."""
        return np.linalg.eigh(self.hamiltonian(np.asarray(k, dtype=float)))

    def band(self, b: int) -> "ReconstructedBand":
        """Band b (0 = lowest) as a dispersion object that ``fermi_surface`` and ``FermiSurface`` accept."""
        if not 0 <= b < self.n_bands:
            raise IndexError(f"band {b} does not exist (0..{self.n_bands - 1})")
        return ReconstructedBand(self, b)

    # ---------------------------------------------------------------- the grid, once
    def on_grid(self, resolution=48) -> np.ndarray:
        """Diagonalise once on the fractional grid of the new lattice; returns and stores the eigenvalues.

        Same grid as ``fermi_surface``: f in [-1/2, 1/2)^3 of the new reciprocal
        basis, k = f @ B'. Shape (n1, n2, n3, N). Eigenvectors are not stored
        (CHANGES.md C21). Calling it again with the same resolution reuses the result.
        """
        res = tuple(np.broadcast_to(np.asarray(resolution, dtype=int), (3,)).tolist())
        if self._grid is not None and self._grid[0] == res:
            return self._grid[1]
        axes = [np.arange(r) / r - 0.5 for r in res]
        F = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        E = self.bands(F @ self.lattice.B)
        self._grid = (res, E)
        return E

    def level_for_electrons(self, electrons: float, resolution=48) -> float:
        """Fermi level holding ``electrons`` per *original* primitive cell (spin included, 0 < electrons < 2).

        Counts all bands together. A new cell holds N x ``electrons``, and each
        state holds 2 (spin-degenerate bands), out of N bands: so the lowest
        fraction ``electrons / 2`` of all the states on the grid is filled, exactly
        as in ``level_for_electrons`` for the original band.
        """
        if not 0 < electrons < 2:
            raise ValueError("a single spin-degenerate band holds between 0 and 2 electrons per cell")
        E = np.sort(self.on_grid(resolution).ravel())
        i = int(round(electrons / 2 * E.size))
        i = min(max(i, 1), E.size - 1)
        return float(0.5 * (E[i - 1] + E[i]))

    def electrons_per_original_cell(self, level: float, resolution=48) -> float:
        """Luttinger count: 2 x (fraction of all states below ``level``)."""
        return float(2.0 * np.mean(self.on_grid(resolution) < level))

    # ---------------------------------------------------------------- step 5: surfaces
    def fermi_surfaces(self, level: float, resolution=48) -> list:
        """One ``FermiSurface`` per band that crosses ``level``, inside the new zone.

        Uses the eigenvalues stored by ``on_grid``: changing ``level`` never
        diagonalises again on the grid. The steps are those of ``fermi_surface``
        (fermisurface.py): periodic closure, marching cubes (Lewiner method),
        fractional -> Cartesian, triangles moved into the zone. Each surface has
        ``band_index`` set, and its ``dispersion`` is that ``ReconstructedBand``,
        so velocities, energies and every drawing function work unchanged.
        """
        E = self.on_grid(resolution)
        res = np.array(E.shape[:3])
        out = []
        for b in range(self.n_bands):
            Eb = E[..., b]
            if not (Eb.min() < level < Eb.max()):
                continue
            Ep = np.pad(Eb, ((0, 1), (0, 1), (0, 1)), mode="wrap")
            verts, faces, _, _ = skimage.measure.marching_cubes(Ep, level=level, spacing=tuple(1.0 / res),
                                                                method="lewiner")
            k = (verts - 0.5) @ self.lattice.B
            k, faces, _ = move_faces_into_zone(k, faces, self.lattice)
            fs = FermiSurface(k, faces, self.lattice, self.band(b), level, filling=float(np.mean(Eb < level)))
            fs.band_index = b
            out.append(fs)
        return out

    def __repr__(self):
        return f"Reconstruction({self.name!r}, N={self.N}, {self.coupling!r})"


class ReconstructedBand:
    """One band of a ``Reconstruction``, usable wherever a dispersion is expected.

    ``energy(k)`` and ``velocity(k)`` diagonalise H at the points given.
    Velocity from the Hellmann-Feynman theorem: v_b = sum_j |psi_bj|^2 v(k + Q_j)
    (exact for a coupling that does not depend on k; design section 1).
    """

    def __init__(self, reconstruction: Reconstruction, b: int):
        self.reconstruction = reconstruction
        self.b = b
        self.lattice = reconstruction.lattice
        self.name = f"{reconstruction.name}, band {b}"

    def energy(self, k) -> np.ndarray:
        return self.reconstruction.bands(k)[..., self.b]

    def weights(self, k) -> np.ndarray:
        """|psi_bj|^2, shape (..., N): weight of this band on the original state k + Q_j."""
        k = np.asarray(k, dtype=float)
        flat = k.reshape(-1, 3)
        out = np.empty((len(flat), self.reconstruction.N))
        for s in range(0, len(flat), Reconstruction.chunk):
            _, vec = self.reconstruction.eigh(flat[s:s + Reconstruction.chunk])
            out[s:s + Reconstruction.chunk] = np.abs(vec[..., :, self.b]) ** 2
        return out.reshape(k.shape[:-1] + (self.reconstruction.N,))

    def velocity(self, k) -> np.ndarray:
        if self.reconstruction.coupling.k_dependent:
            raise NotImplementedError("k-dependent couplings are not part of the first prototype")
        k = np.asarray(k, dtype=float)
        w = self.weights(k)                                                    # (..., N)
        v = self.reconstruction.dispersion.velocity(k[..., None, :] + self.reconstruction.Q.cartesian)
        return np.einsum("...j,...jc->...c", w, v)
