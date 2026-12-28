"""brillouinzone: Brillouin zones and Fermi surfaces built from .cif files.

Rewrite (December 2026) of the 2024 M2 code kept in ``m2_2024/``. Pure numpy /
scipy / scikit-image / pymatgen, no dependence on ``cuprates_transport``.
See docs/DOCUMENTATION.md and CHANGES.md.
"""
from .lattice import BravaisLattice, Crystal, Shell
from .zone import BrillouinZone
from .tightbinding import TightBinding, FunctionDispersion
from .fermisurface import FermiSurface, fermi_surface, level_for_electrons, move_faces_into_zone
from .folding import fold, fold_classes, supercell_matrix_2d
from .reconstruction import (IsotropicGap, OrderingVectors, Reconstruction, ReconstructedBand,  # CHANGES.md R12
                             ordering_vectors, reduced_basis, superlattice_from_ordering)

__version__ = "0.3.0"   # 0.2.0: pmg_ attribute names (C15); 0.3.0: energy scale (C17). Also read by pyproject.toml

__all__ = [
    "BravaisLattice", "Crystal", "Shell", "BrillouinZone", "TightBinding",
    "FunctionDispersion", "FermiSurface", "fermi_surface", "level_for_electrons", "move_faces_into_zone",
    "fold", "fold_classes", "supercell_matrix_2d",
    "IsotropicGap", "OrderingVectors", "Reconstruction", "ReconstructedBand", "ordering_vectors",
    "reduced_basis", "superlattice_from_ordering",
]
