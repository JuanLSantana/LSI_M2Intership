"""Fermi surfaces as triangle meshes inside an arbitrary first Brillouin zone.

How it works (``fermi_surface``):

1. Sample epsilon(k) on a regular grid in *fractional* coordinates of the
   reciprocal basis, f in [-1/2, 1/2)^3, so the grid covers exactly one period
   of the dispersion whatever the shape of the cell. No point is sampled twice
   (CHANGES.md B5).
2. Close the grid periodically (copy the first layer after the last one) and
   run marching cubes on it. Vertices come out in fractional coordinates.
3. Convert to Cartesian, k = f @ B.
4. Move the surface into the first Brillouin zone *triangle by triangle*: each
   triangle is shifted by the reciprocal vector that brings its centroid into
   the zone, so triangles are never torn apart (CHANGES.md B2). Triangles cut
   by a zone face stick out by less than one grid step.
5. Evaluate energies and velocities at the final Cartesian vertices with the
   same dispersion object, so velocities are always normal to the surface
   (CHANGES.md B1).
"""
from __future__ import annotations

import numpy as np

from .lattice import BravaisLattice


class FermiSurface:
    """A triangulated iso-energy surface.

    Attributes
    ----------
    vertices : (N, 3) Cartesian k (A^-1)
    faces    : (M, 3) vertex indices of each triangle
    velocities : (N, 3) d(epsilon)/dk at the vertices
    lattice  : the lattice whose zone the surface lives in
    dispersion : object with ``energy(k)`` and ``velocity(k)``
    level    : the energy of the surface
    face_offset : (M, 3) Cartesian vector to add to a triangle to get back to where the
                 dispersion was evaluated (zero except after folding)
    face_label : (M, 3) integer label of the folded copy each triangle belongs to
                 (zero except after folding, see ``folding.fold``)
    filling  : fraction of the zone with epsilon < level (from the grid), if known
    """

    def __init__(self, vertices, faces, lattice: BravaisLattice, dispersion, level,
                 face_offset=None, face_label=None, filling=None):
        self.vertices = np.asarray(vertices, dtype=float)
        self.faces = np.asarray(faces, dtype=int)
        self.lattice = lattice
        self.dispersion = dispersion
        self.level = float(level)
        m = len(self.faces)
        self.face_offset = np.zeros((m, 3)) if face_offset is None else np.asarray(face_offset, float)
        self.face_label = np.zeros((m, 3), int) if face_label is None else np.asarray(face_label, int)
        self.filling = filling
        self._velocities = None

    # ---------------------------------------------------------- geometry
    @property
    def triangles(self) -> np.ndarray:
        return self.vertices[self.faces]

    @property
    def face_normals(self) -> np.ndarray:
        """Unnormalised normals (length = 2 x area)."""
        t = self.triangles
        return np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])

    @property
    def areas(self) -> np.ndarray:
        return 0.5 * np.linalg.norm(self.face_normals, axis=1)

    @property
    def area(self) -> float:
        return float(self.areas.sum())

    @property
    def centroids(self) -> np.ndarray:
        return self.triangles.mean(axis=1)

    @property
    def vertex_weights(self) -> np.ndarray:
        """Surface element dk attached to each vertex (1/3 of each touching triangle).

        Same definition as ``dkf`` in the 2024 code; sums to ``area``.
        """
        w = np.zeros(len(self.vertices))
        np.add.at(w, self.faces.ravel(), np.repeat(self.areas / 3.0, 3))
        return w

    # ----------------------------------------------------------- physics
    @property
    def velocities(self) -> np.ndarray:
        if self._velocities is None:
            self._velocities = self.dispersion.velocity(self._unfolded_vertices())
        return self._velocities

    @property
    def energies(self) -> np.ndarray:
        """epsilon at the vertices (should equal ``level`` up to grid error)."""
        return self.dispersion.energy(self._unfolded_vertices())

    def _unfolded_vertices(self) -> np.ndarray:
        """Vertices moved back to where the dispersion was evaluated (differs only after folding)."""
        if not np.any(self.face_offset):
            return self.vertices
        voff = np.zeros((len(self.vertices), 3))
        voff[self.faces.ravel()] = np.repeat(self.face_offset, 3, axis=0)
        return self.vertices + voff

    def normal_alignment(self) -> np.ndarray:
        """|cos| of the angle between each face normal and the mean velocity of its vertices.

        Should be close to 1 everywhere: velocities are perpendicular to the Fermi surface.
        This is the check that exposes the 2024 rotation bug (CHANGES.md B1).
        """
        n = self.face_normals
        v = self.velocities[self.faces].mean(axis=1)
        c = np.einsum("ij,ij->i", n, v) / (np.linalg.norm(n, axis=1) * np.linalg.norm(v, axis=1) + 1e-300)
        return np.abs(c)

    def electrons_per_cell(self) -> float | None:
        """2 x filling (spin-degenerate band), the Luttinger count; None if unknown."""
        return None if self.filling is None else 2.0 * self.filling

    def slice(self, normal=(0, 0, 1), offset: float = 0.0) -> np.ndarray:
        """Line segments (S, 2, 3) where the plane k.normal = offset cuts the surface."""
        nrm = np.asarray(normal, dtype=float)
        nrm = nrm / np.linalg.norm(nrm)
        t = self.triangles
        d = t @ nrm - offset                                   # (M, 3)
        segs = []
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            # vertex a alone on one side
            m = (np.sign(d[:, a]) != np.sign(d[:, b])) & (np.sign(d[:, a]) != np.sign(d[:, c])) & (d[:, a] != 0)
            if not np.any(m):
                continue
            ta, tb, tc = t[m, a], t[m, b], t[m, c]
            da, db, dc = d[m, a], d[m, b], d[m, c]
            p1 = ta + (tb - ta) * (da / (da - db))[:, None]
            p2 = ta + (tc - ta) * (da / (da - dc))[:, None]
            segs.append(np.stack([p1, p2], axis=1))
        return np.concatenate(segs) if segs else np.empty((0, 2, 3))

    def __repr__(self):
        return (f"FermiSurface(level={self.level:g}, {len(self.vertices)} vertices, "
                f"{len(self.faces)} triangles, area={self.area:.4f} A^-2)")


def fermi_surface(dispersion, level: float = 0.0, resolution=48, in_bz: bool = True,
                  lattice: BravaisLattice | None = None) -> FermiSurface:
    """Compute the surface epsilon(k) = level.

    Parameters
    ----------
    dispersion : ``TightBinding`` or ``FunctionDispersion`` (anything with
        ``energy(k)``, ``velocity(k)`` and ``lattice``)
    level : Fermi energy, same units as the dispersion
    resolution : grid points per reciprocal vector, int or 3 ints
    in_bz : move the surface into the first Brillouin zone (default). If False
        the surface stays in the parallelepiped f in [-1/2, 1/2)^3.
    lattice : lattice providing the periodicity; defaults to ``dispersion.lattice``
    """
    from skimage.measure import marching_cubes

    lattice = lattice or dispersion.lattice
    res = np.broadcast_to(np.asarray(resolution, dtype=int), (3,))
    axes = [np.arange(r) / r - 0.5 for r in res]
    F = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)        # (n1, n2, n3, 3)
    E = dispersion.energy(F @ lattice.B)
    if not (E.min() < level < E.max()):
        raise ValueError(f"level {level:g} is outside the band [{E.min():g}, {E.max():g}]")
    filling = float(np.mean(E < level))
    Ep = np.pad(E, ((0, 1), (0, 1), (0, 1)), mode="wrap")            # periodic closure
    verts, faces, _, _ = marching_cubes(Ep, level=level, spacing=tuple(1.0 / res), method="lewiner")
    frac = verts - 0.5
    k = frac @ lattice.B
    if not in_bz:
        fs = FermiSurface(k, faces, lattice, dispersion, level, filling=filling)
        return fs
    k, faces, _ = move_faces_into_zone(k, faces, lattice)
    return FermiSurface(k, faces, lattice, dispersion, level, filling=filling)


def move_faces_into_zone(vertices, faces, lattice: BravaisLattice):
    """Shift each triangle by the reciprocal vector that brings its centroid into ``lattice``'s zone.

    Returns (new_vertices, new_faces, n) with n (M, 3) the integer coordinates
    (basis ``lattice.B``) of the vector subtracted from each triangle. Vertices
    shared by triangles that move differently are duplicated.
    """
    centroids = vertices[faces].mean(axis=1)
    _, n = lattice.bz.reduce(centroids, return_n=True)
    # unique (vertex, shift) pairs
    key_v = faces.ravel()
    key_s = np.repeat(n, 3, axis=0)
    keys = np.column_stack([key_v, key_s])
    uniq, inverse = np.unique(keys, axis=0, return_inverse=True)
    new_vertices = vertices[uniq[:, 0]] - uniq[:, 1:] @ lattice.B
    new_faces = inverse.reshape(-1, 3)
    return new_vertices, new_faces, n


def level_for_electrons(dispersion, electrons: float, resolution=48, lattice: BravaisLattice | None = None) -> float:
    """Energy at which the band holds ``electrons`` per primitive cell (spin included, 0 < electrons < 2).

    Uses the same fractional grid as ``fermi_surface`` (Luttinger count on the grid).
    """
    if not 0 < electrons < 2:
        raise ValueError("a single spin-degenerate band holds between 0 and 2 electrons")
    lattice = lattice or dispersion.lattice
    res = np.broadcast_to(np.asarray(resolution, dtype=int), (3,))
    axes = [np.arange(r) / r - 0.5 for r in res]
    F = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
    E = np.sort(dispersion.energy(F @ lattice.B).ravel())
    i = int(round(electrons / 2 * E.size))
    i = min(max(i, 1), E.size - 1)
    return float(0.5 * (E[i - 1] + E[i]))
