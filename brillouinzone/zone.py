"""The first Brillouin zone (Wigner-Seitz cell of the reciprocal lattice).

A wavevector k is in the first Brillouin zone when the origin is the reciprocal
lattice point closest to it. Equivalently, for every reciprocal lattice vector G,

    k . G <= |G|^2 / 2.

Only a few G (the "Voronoi-relevant" ones, one per pair of opposite faces of
the zone) actually matter, so the zone is stored as that short list of G.
This replaces the 2024 approach (a Delaunay triangulation of a cloud of points
interpolated between the zone's vertices, rebuilt for every translated copy of
the zone). See CHANGES.md (C4, C5).
"""
from __future__ import annotations

import itertools

import numpy as np


class BrillouinZone:
    """First Brillouin zone of the reciprocal lattice whose primitive vectors are the rows of ``B``."""

    def __init__(self, B, tol: float = 1e-9):
        from pymatgen.core import Lattice

        self.B = np.array(B, dtype=float)
        self.tol = tol
        rl = Lattice(self.B)
        self.B_reduced = rl.get_lll_reduced_lattice().matrix.copy()
        self._B_reduced_inv = np.linalg.inv(self.B_reduced)
        self._B_inv = np.linalg.inv(self.B)
        self.G = self._relevant_vectors()            # (m, 3)
        self._half_G2 = 0.5 * np.einsum("ij,ij->i", self.G, self.G)
        # faces as ordered vertex loops, for plotting (pymatgen Wigner-Seitz cell)
        self.faces = [np.array(f) for f in rl.get_wigner_seitz_cell()]
        self.vertices = _unique_rows(np.concatenate(self.faces))

    # ------------------------------------------------------------ geometry
    def _relevant_vectors(self) -> np.ndarray:
        """Reciprocal vectors whose bisecting plane touches the zone."""
        rng = range(-2, 3)
        n = np.array([c for c in itertools.product(rng, rng, rng) if any(c)])
        G = n @ self.B_reduced
        half = 0.5 * G
        G2half = 0.5 * np.einsum("ij,ij->i", G, G)
        # G is relevant if G/2 is not strictly outside the zone defined by all the others
        score = half @ G.T - G2half[None, :]            # (k, k): (G_i/2).G_j - |G_j|^2/2
        scale = np.max(G2half)
        ok = np.all(score <= 1e-9 * scale, axis=1)
        return G[ok]

    @property
    def volume(self) -> float:
        return abs(np.linalg.det(self.B))

    @property
    def inradius(self) -> float:
        """Radius of the largest sphere centred at Gamma that fits in the zone."""
        return 0.5 * np.min(np.linalg.norm(self.G, axis=1))

    @property
    def circumradius(self) -> float:
        """Distance from Gamma to the farthest corner of the zone."""
        return float(np.max(np.linalg.norm(self.vertices, axis=1)))

    # ------------------------------------------------------------ queries
    def contains(self, k, tol: float | None = None) -> np.ndarray:
        """Boolean mask: which points k (shape (..., 3)) are inside the zone (boundary included)."""
        k = np.asarray(k, dtype=float)
        tol = self.tol if tol is None else tol
        excess = k @ self.G.T - self._half_G2
        return np.all(excess <= tol * (1 + self._half_G2), axis=-1)

    def reduce(self, k, return_n: bool = False):
        """Move each point k into the first zone by a reciprocal lattice vector.

        Returns ``k_reduced`` (and, if ``return_n``, the integer coordinates n of
        the vector that was subtracted, in the basis ``B``: k = k_reduced + n @ B).
        On a zone boundary the choice between equivalent images is deterministic
        but arbitrary.
        """
        k = np.asarray(k, dtype=float)
        shape = k.shape
        kk = k.reshape(-1, 3)
        # 1) bring into the parallelepiped of the reduced basis centred at Gamma
        f = kk @ self._B_reduced_inv
        kr = kk - np.rint(f) @ self.B_reduced
        # 2) with a reduced basis the closest lattice point is among the 27 neighbours
        cand = np.array(list(itertools.product((-1, 0, 1), repeat=3))) @ self.B_reduced
        for _ in range(3):
            trial = kr[:, None, :] - cand[None, :, :]            # (N, 27, 3)
            best = np.argmin(np.einsum("nij,nij->ni", trial, trial), axis=1)
            shift = cand[best]
            if not np.any(np.abs(shift) > 0):
                break
            kr = kr - shift
        kr = kr.reshape(shape)
        if not return_n:
            return kr
        n = np.rint((k - kr).reshape(-1, 3) @ self._B_inv).astype(int).reshape(shape)
        return kr, n

    def which_zone_copy(self, k) -> np.ndarray:
        """Integer coordinates n (basis B) of the zone copy, centred at n @ B, that contains each k."""
        return self.reduce(k, return_n=True)[1]

    def random_points(self, n: int, rng=None) -> np.ndarray:
        """n points uniformly distributed inside the zone."""
        rng = np.random.default_rng(rng)
        f = rng.random((n, 3)) - 0.5
        return self.reduce(f @ self.B)

    def cross_section(self, normal=(0, 0, 1), offset: float = 0.0) -> np.ndarray:
        """Polygon (ordered 3D vertices) where the plane k.normal = offset cuts the zone."""
        from scipy.spatial import HalfspaceIntersection

        nrm = np.asarray(normal, dtype=float)
        nrm = nrm / np.linalg.norm(nrm)
        u, v = _plane_basis(nrm)
        p0 = offset * nrm
        # constraint (G.u) x + (G.v) y - (|G|^2/2 - G.p0) <= 0
        hs = np.column_stack([self.G @ u, self.G @ v, -(self._half_G2 - self.G @ p0)])
        try:
            hi = HalfspaceIntersection(hs, np.zeros(2))
        except Exception:
            return np.empty((0, 3))
        pts = hi.intersections
        c = pts.mean(axis=0)
        pts = pts[np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))]
        return p0 + pts[:, :1] * u + pts[:, 1:] * v

    def __repr__(self):
        return f"BrillouinZone(volume={self.volume:.4f} A^-3, {len(self.faces)} faces)"


def _unique_rows(x, decimals: int = 8) -> np.ndarray:
    _, idx = np.unique(np.round(x, decimals), axis=0, return_index=True)
    return x[np.sort(idx)]


def _plane_basis(n):
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(n, a)
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    return u, v
