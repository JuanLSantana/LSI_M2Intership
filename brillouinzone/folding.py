"""Folding a Fermi surface into the smaller Brillouin zone of a new periodicity.

When the crystal acquires a longer period (magnetic order, charge order, a
structural distortion...), its lattice becomes a sublattice of the original one:
A' = M @ A with M an integer matrix and N = |det M| > 1. The new zone is N
times smaller. Without any coupling between bands, the electronic states do
not change; they are only relabelled: every k of the original zone is written
as k = k' + G' with k' in the new zone and G' a reciprocal vector of the *new*
lattice. The folded Fermi surface is the original one cut into pieces and
translated by those G'. It has the same total area and holds the same number
of electrons (N times more per new cell).

This module does that relabelling only. Opening gaps where folded sheets cross
needs a Hamiltonian that couples k and k + Q, which is a physics choice that is
not made here (see DOCUMENTATION.md, "Limits").
"""
from __future__ import annotations

import numpy as np

from .fermisurface import FermiSurface, move_faces_into_zone
from .lattice import BravaisLattice


def fold(fs: FermiSurface, superlattice: BravaisLattice) -> FermiSurface:
    """Fold ``fs`` into the first Brillouin zone of ``superlattice``.

    ``superlattice`` must be a sublattice of ``fs.lattice`` (e.g.
    ``fs.lattice.supercell(M)``). Each triangle gets a ``face_label``: the
    integer coordinates, in the basis of ``superlattice.B``, of the vector G'
    it was moved by. ``fold_classes`` groups those labels into the N distinct
    folded copies.
    """
    if not superlattice.is_sublattice_of(fs.lattice):
        raise ValueError("the new lattice must be a sublattice (supercell) of the surface's lattice")
    v, f, n = move_faces_into_zone(fs.vertices, fs.faces, superlattice)
    # Cartesian offset back to where the dispersion was evaluated
    offset_new = n @ superlattice.B
    # carry any earlier offset (folding twice)
    old_offset = fs.face_offset
    # faces are in the same order as fs.faces
    offset = offset_new + old_offset
    out = FermiSurface(v, f, superlattice, fs.dispersion, fs.level,
                       face_offset=offset, face_label=n, filling=fs.filling)
    # the lattice before any folding: copies are counted with respect to it, even after
    # folding twice (CHANGES.md F1)
    parent = getattr(fs, "parent_lattice", None)
    out.parent_lattice = fs.lattice if parent is None else parent
    return out


def fold_classes(fs: FermiSurface) -> np.ndarray:
    """Integer class (0..N-1) of each triangle of a folded surface.

    Each triangle was moved by a total vector G' (``face_offset``, summed over
    every fold). Two triangles are in the same folded copy when their G' differ
    by a reciprocal vector of the original lattice, the one before the first
    fold. Returns an int array of length len(fs.faces).
    """
    parent = getattr(fs, "parent_lattice", None)
    if parent is None:
        return np.zeros(len(fs.faces), int)
    G = fs.face_offset                            # total Cartesian vector each triangle was moved by
    frac = G @ np.linalg.inv(parent.B)            # coordinates in the original reciprocal basis
    frac = np.round(frac - np.floor(frac + 1e-6), 6) % 1.0
    _, cls = np.unique(frac, axis=0, return_inverse=True)
    return cls.reshape(-1)


def supercell_matrix_2d(m11, m12, m21, m22) -> np.ndarray:
    """3x3 integer matrix that changes the in-plane period and keeps the third vector."""
    return np.array([[m11, m12, 0], [m21, m22, 0], [0, 0, 1]], dtype=int)
