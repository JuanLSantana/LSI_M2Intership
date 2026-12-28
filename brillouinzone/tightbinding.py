"""Single-band tight-binding dispersions defined on the lattice from the .cif file.

    epsilon(k) = onsite + sum_R t_R cos(k . R)

The sum runs over every lattice vector R that has a hopping, *both* R and -R.
Hoppings are stored by the integer coordinates n of R in the primitive basis
(R = n @ A), not by Cartesian components. Two consequences:

* the dispersion can never be misaligned with the Brillouin zone, because both
  come from the same lattice vectors (this is what went wrong in 2024, see
  CHANGES.md B1);
* when the lattice is deformed, the same hoppings sit on the deformed vectors,
  so the Fermi surface follows the deformation automatically (``on_lattice``).

Energy scale (CHANGES.md C17). Every builder takes ``scale``: the numbers you
type (hoppings and onsite) are in units of ``scale``, and the model stores and
returns absolute energies, ``scale * value``. So ``from_shells(lat, {1: -1.0,
2: 0.19}, scale=420.0)`` is a model with t = 420 meV and t'/t = -0.19. The rule:
what goes in is in units of ``scale``; what comes out (``energy``, ``velocity``,
``band_range``, the attributes ``t`` and ``onsite``) is absolute. ``scale``
defaults to 1, which means the numbers typed are already absolute energies.

Relation to the 2024 strings: a 2024 term written as
``t*(cos(k.R1) + cos(k.R2) + cos(k.R3))`` lists each +-R pair once, so it equals
``(t/2) * sum over the 6 vectors``. Use t_new = t_old / 2 (CHANGES.md C7).
"""
from __future__ import annotations

import numpy as np

from .lattice import BravaisLattice


class TightBinding:
    """A single-band tight-binding model.

    Attributes: ``lattice``; ``n`` (integer coordinates of the hopping vectors,
    one row each); ``t`` (absolute hopping on each vector); ``onsite`` (absolute);
    ``scale`` (the energy unit the model was typed in); ``name``.
    """

    def __init__(self, lattice: BravaisLattice, n, t, onsite: float = 0.0, name: str = "",
                 scale: float = 1.0):
        self.lattice = lattice
        self.n = np.atleast_2d(np.asarray(n, dtype=int))
        self.scale = float(scale)
        if self.scale == 0:
            raise ValueError("scale must not be zero")
        self.t = self.scale * np.asarray(t, dtype=float).reshape(-1)
        if len(self.n) != len(self.t):
            raise ValueError("one hopping value per lattice vector")
        self.onsite = self.scale * float(onsite)
        self.name = name

    # ----------------------------------------------------------- builders
    @classmethod
    def from_shells(cls, lattice: BravaisLattice, hoppings: dict, onsite: float = 0.0,
                    name: str = "", shells=None, scale: float = 1.0) -> "TightBinding":
        """Hopping ``hoppings[s]`` on every vector of neighbour shell s (1 = nearest).

        ``hoppings`` and ``onsite`` are in units of ``scale`` (default 1).
        ``shells`` can be passed (from ``lattice.shells(...)``) to control how
        shells were split; otherwise they are computed up to the largest shell asked for.
        """
        if shells is None:
            need = max(hoppings)
            L = 1.5 * np.min(np.linalg.norm(lattice.A, axis=1))
            shells = lattice.shells(L)
            while len(shells) < need:
                L *= 1.4
                shells = lattice.shells(L)
        by_index = {s.index: s for s in shells}
        n, t = [], []
        for s, ts in hoppings.items():
            if ts == 0:
                continue
            n.append(by_index[s].n)
            t.append(np.full(by_index[s].size, ts, dtype=float))
        if not n:
            n, t = np.zeros((0, 3), int), np.zeros(0)
        else:
            n, t = np.concatenate(n), np.concatenate(t)
        return cls(lattice, n, t, onsite=onsite, name=name, scale=scale)

    @classmethod
    def from_vectors(cls, lattice: BravaisLattice, hoppings, onsite: float = 0.0,
                     name: str = "", symmetrize: bool = True, scale: float = 1.0) -> "TightBinding":
        """Hoppings given as ``[(n, t), ...]`` with n integer coordinates of R.

        t and ``onsite`` are in units of ``scale`` (default 1). With
        ``symmetrize`` (default) -R is added for every R given alone, so the
        dispersion is real and even in k.
        """
        d = {}
        for n, t in hoppings:
            n = tuple(int(x) for x in n)
            d[n] = d.get(n, 0.0) + t
            if symmetrize:
                m = tuple(-x for x in n)
                if m not in [tuple(h[0]) for h in hoppings]:
                    d[m] = d.get(m, 0.0) + t
        return cls(lattice, list(d.keys()), list(d.values()), onsite=onsite, name=name, scale=scale)

    # ------------------------------------------------------------- physics
    @property
    def R(self) -> np.ndarray:
        """Cartesian hopping vectors (Angstrom)."""
        return self.n @ self.lattice.A

    def energy(self, k) -> np.ndarray:
        k = np.asarray(k, dtype=float)
        if len(self.t) == 0:
            return np.full(k.shape[:-1], self.onsite)
        return self.onsite + np.cos(k @ self.R.T) @ self.t

    def velocity(self, k) -> np.ndarray:
        """Gradient d(epsilon)/dk (energy x Angstrom). Divide by hbar for a velocity."""
        k = np.asarray(k, dtype=float)
        if len(self.t) == 0:
            return np.zeros_like(k)
        return -(np.sin(k @ self.R.T) * self.t) @ self.R

    def band_range(self, samples: int = 20000, rng=0):
        """Approximate (min, max) of the band from random k in the zone."""
        k = self.lattice.bz.random_points(samples, rng=rng)
        e = self.energy(k)
        return float(e.min()), float(e.max())

    # ------------------------------------------------------ transformations
    def _copy(self, lattice=None, onsite=None, name=None) -> "TightBinding":
        """A copy with the same absolute hoppings and the same scale (no rounding)."""
        new = TightBinding(lattice if lattice is not None else self.lattice, self.n, self.t,
                           onsite=self.onsite if onsite is None else onsite,
                           name=self.name if name is None else name)
        new.scale = self.scale
        return new

    def on_lattice(self, lattice: BravaisLattice, name: str = "") -> "TightBinding":
        """Same hoppings (same integer n) on another lattice, e.g. a deformed one.

        Valid when ``lattice`` is a deformation of this one made with
        ``BravaisLattice.deformed`` (so that n keeps its meaning).
        """
        return self._copy(lattice=lattice, name=name or self.name)

    def with_onsite(self, onsite: float) -> "TightBinding":
        """Same hoppings, new onsite energy, given in units of ``scale`` like the builders."""
        return self._copy(onsite=self.scale * float(onsite))

    def describe(self) -> str:
        """Table of the model: one line per distance |R|, values in units of scale and absolute."""
        s = self.scale
        lines = [f"TightBinding {self.name!r}: {len(self.t)} hopping vectors, energy scale {s:+.5g}",
                 f"  onsite = {self.onsite / s + 0.0:+.5g} x scale = {self.onsite + 0.0:+.5g}"]   # + 0.0 turns -0 into 0
        L = np.round(np.linalg.norm(self.R, axis=1), 4)
        for length in np.unique(L):
            sel = L == length
            ts = np.unique(np.round(self.t[sel], 10))
            vals = ", ".join(f"{x / s + 0.0:+.5g} x scale = {x + 0.0:+.5g}" for x in ts)
            lines.append(f"  |R| = {length:.4f} A: {sel.sum()} vectors, t = {vals}")
        return "\n".join(lines)


class FunctionDispersion:
    """Wrap any periodic function epsilon(k) (k Cartesian, shape (..., 3)).

    The velocity is taken by central finite differences unless ``velocity`` is
    given. The function must be periodic on ``lattice``'s reciprocal lattice
    for the Fermi surface construction to be meaningful.
    """

    def __init__(self, lattice: BravaisLattice, energy, velocity=None, step: float = 1e-5, name: str = ""):
        self.lattice = lattice
        self._e = energy
        self._v = velocity
        self.step = step
        self.name = name

    def energy(self, k):
        return np.asarray(self._e(np.asarray(k, dtype=float)), dtype=float)

    def velocity(self, k):
        k = np.asarray(k, dtype=float)
        if self._v is not None:
            return np.asarray(self._v(k), dtype=float)
        h = self.step
        out = np.empty_like(k)
        for i in range(3):
            dk = np.zeros(3)
            dk[i] = h
            out[..., i] = (self._e(k + dk) - self._e(k - dk)) / (2 * h)
        return out
