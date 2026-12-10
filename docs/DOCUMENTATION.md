# `brillouinzone`: documentation

`brillouinzone` builds Brillouin zones and Fermi surfaces from a .cif file, and transforms them: folding into a new periodicity, deforming the lattice, changing the primitive basis. It is the December 2026 rewrite of the Brillouin zone part of the 2024 M2 code (`m2_2024/`). What changed and why is in `CHANGES.md`; what it can do, with figures, is in `showcase/SHOWCASE.md`.

## 1. Install and run

```bash
pip install -e .            # numpy, scipy, scikit-image, matplotlib, pymatgen
pip install pytest
pytest                      # 44 tests, a few seconds
python showcase/make_showcase.py   # regenerates showcase/SHOWCASE.md and its figures
```

Minimal example:

```python
import brillouinzone as bzp

crystal = bzp.Crystal.from_cif("m2_2024/examples/cif_files/CoPdO2.cif")
print(crystal.summary())

# a tight-binding band: one hopping value per neighbour shell
for s in crystal.lattice.shells(7.6):
    print(s.index, s.length, s.size)
tb = bzp.TightBinding.from_shells(crystal.lattice, {1: -394.5, 2: 17.5, 3: 52.3, 4: -3.9}, onsite=276.2)

fs = bzp.fermi_surface(tb, level=0.0, resolution=64)   # triangle mesh in the first zone
fs.vertices, fs.faces, fs.vertex_weights, fs.velocities  # what a transport code needs

new = crystal.lattice.supercell(bzp.supercell_matrix_2d(1, 1, -1, 2))   # sqrt3 x sqrt3
folded = bzp.fold(fs, new)
```

## 2. Conventions

| Quantity | Convention |
| --- | --- |
| Vectors | Rows. `A[i]` is the i-th real-space primitive vector, `B[i]` the i-th reciprocal vector. A point with fractional coordinates f is at `f @ A` (or `f @ B`). |
| Reciprocal vectors | Include 2π: `A @ B.T = 2π·1`. Wavevectors are in Å⁻¹ (same as pymatgen's `reciprocal_lattice`). |
| Frame | The frame of pymatgen's conventional standard cell. Hexagonal and rhombohedral: c along z, nearest in-plane neighbour along x. Tetragonal: a along x, c along z. The primitive vectors are given in this same frame. |
| Primitive vectors | LLL-reduced (short and nearly orthogonal) and right-handed. Their choice does not change the zone. |
| Energies | Whatever unit the hoppings are in (the showcase uses meV). |
| Dispersion | ε(k) = onsite + Σ_R t_R cos(k·R), summed over every hopping vector, R and −R both included. |
| Velocities | ∇_k ε in energy × Å. Divide by ħ for a velocity. |
| Electron count | 2 × (fraction of the zone with ε < level): one spin-degenerate band holds 0 to 2 electrons per primitive cell. |

Converting a 2024 dispersion string: a term `t*(cos(k·R1) + cos(k·R2) + cos(k·R3))` that lists each ±R once becomes shell value `t/2`. Cuprate strings `-2*t*(cos(a*kx)+cos(b*ky))`, `-4*tp*cos(a*kx)*cos(b*ky)`, `-2*tpp*(cos(2a kx)+cos(2b ky))` become shell values −t, −t', −t''. Watch the sign of μ: PdCoO2 strings had `mu + ...` (onsite = +μ), cuprate strings `-mu - ...` (onsite = −μ). Multiply everything by the energy scale.

## 3. How it works

### 3.1 From .cif to lattice (`lattice.py`)

`Crystal.from_cif(path)`:

1. reads the file with pymatgen (`Structure.from_file`);
2. finds the space group (`SpacegroupAnalyzer`, `symprec=0.01` by default) and takes the conventional standard cell;
3. finds the primitive cell of that structure with `get_primitive_structure()`, which keeps the Cartesian frame;
4. LLL-reduces the primitive vectors and makes the basis right-handed.

The result: `crystal.lattice` (primitive `BravaisLattice`), `crystal.conventional` (conventional `BravaisLattice`), `crystal.structure` (pymatgen structure), `crystal.spacegroup`, `crystal.formula`.

Why not `get_primitive_standard_structure()` as in 2024: its orientation changed between pymatgen versions (CHANGES.md B7).

### 3.2 Neighbour shells

`lattice.shells(max_length)` lists all lattice vectors up to `max_length`, grouped by length. Each `Shell` has `index` (1 = nearest), `length`, `size`, `vectors` (Cartesian) and `n` (integer coordinates in the primitive basis). Vectors of equal length always share a shell. If two symmetry-inequivalent sets have the same length (possible in low-symmetry crystals), split them by hand with `TightBinding.from_vectors`.

For a one-atom-per-site band (Pd in PdCoO2, Cu in the cuprates), these are the hopping vectors.

### 3.3 The Brillouin zone (`zone.py`)

The first zone is the set of k closer to Γ than to any other reciprocal lattice point:

$$ \mathbf{k}\cdot\mathbf{G} \le \tfrac{1}{2}|\mathbf{G}|^2 \quad \text{for every reciprocal vector } \mathbf{G}. $$

Only the G whose bisecting planes touch the zone matter (14 for every lattice in the examples). `BrillouinZone` finds them among the combinations −2..2 of an LLL-reduced reciprocal basis by keeping the G for which G/2 is not strictly outside the planes of all the others. It stores them in `bz.G`.

| Method or attribute | What it gives |
| --- | --- |
| `contains(k, tol)` | Boolean mask: inside or on the boundary |
| `reduce(k, return_n=False)` | Image of each k inside the zone; with `return_n`, the integers n with k = k_reduced + n·B |
| `which_zone_copy(k)` | n alone: which translated copy of the zone each k is in |
| `cross_section(normal, offset)` | Ordered polygon where the plane k·normal = offset cuts the zone |
| `random_points(n)` | Uniform random points in the zone |
| `faces`, `vertices` | Face polygons (from pymatgen's Wigner-Seitz cell) and corners, for plotting |
| `volume`, `inradius`, `circumradius` | Zone volume (Å⁻³), largest inscribed sphere radius, farthest corner |

`reduce` works by nearest lattice point: it writes k in the LLL-reduced reciprocal basis, subtracts the rounded coordinates, then compares the 27 neighbouring lattice points and keeps the closest, repeating until nothing changes. With a reduced basis the closest point is always among those 27. On a zone face two images are equally close; the choice is deterministic but arbitrary.

### 3.4 Dispersions (`tightbinding.py`)

`TightBinding(lattice, n, t, onsite)` stores hoppings by integer coordinates n (R = n·A). Builders:

- `TightBinding.from_shells(lattice, {shell_index: t, ...}, onsite)`: the same t on every vector of a shell;
- `TightBinding.from_vectors(lattice, [(n, t), ...], onsite)`: explicit vectors; −R is added for each R given alone.

Methods: `energy(k)`, `velocity(k)` (analytic gradient), `band_range()`, `describe()` (table of |R|, number of vectors, t), `on_lattice(other)` (same hoppings on a deformed lattice), `with_onsite(value)`.

Because hoppings are lattice vectors of the .cif lattice, ε is periodic on the zone by construction, and orientation mistakes like the 2024 rotation (CHANGES.md B1) cannot happen.

`FunctionDispersion(lattice, energy, velocity=None)` wraps any periodic function of Cartesian k, with finite-difference velocities if no gradient is given.

### 3.5 Fermi surfaces (`fermisurface.py`)

`fermi_surface(dispersion, level, resolution=48, in_bz=True)`:

1. evaluates ε on the grid f ∈ {0, 1/n, ..., (n−1)/n} − 1/2 along each reciprocal vector, i.e. one full period whatever the cell shape, with no duplicated points;
2. closes the grid periodically and runs scikit-image marching cubes (Lewiner) at `level`;
3. converts vertices to Cartesian k = f·B;
4. moves each triangle into the first zone by the reciprocal vector that brings its centroid inside (vertices duplicated where neighbouring triangles move differently);
5. records the filling (fraction of grid points below `level`).

`FermiSurface` attributes and methods:

| Name | Meaning |
| --- | --- |
| `vertices` (N, 3), `faces` (M, 3) | The mesh, in Å⁻¹ |
| `areas`, `area` | Triangle areas and total area (Å⁻²) |
| `vertex_weights` | Area attached to each vertex (one third of each touching triangle); same as `dkf` in 2024; sums to `area` |
| `centroids`, `face_normals`, `triangles` | Per-triangle geometry |
| `velocities`, `energies` | ∇ε and ε at the vertices, evaluated where the dispersion was computed |
| `normal_alignment()` | |cos| between each triangle normal and its velocity; should be ≈ 1 |
| `filling`, `electrons_per_cell()` | Fraction of the zone below the level; 2 × filling |
| `slice(normal, offset)` | Line segments where a plane cuts the surface |
| `face_label`, `face_offset` | Set by folding (see 3.6) |

`level_for_electrons(dispersion, electrons, resolution)` gives the level at which the band holds a given number of electrons per primitive cell.

**Choosing the resolution.** `resolution` is the number of grid points per reciprocal vector. The area error falls like (h/r)², where h = |b|/resolution and r is the smallest radius of curvature of the surface. It is below 1% when r is at least about 8 grid steps (showcase, section 7). For PdCoO2 the area changes by less than 0.2% between 48 and 80. A 64³ grid takes about 0.2 s.

### 3.6 Transformations (`lattice.py`, `folding.py`)

**New periodicity (folding).** `lattice.supercell(M)` returns the lattice with primitive vectors M·A (M integer, N = |det M|). Its cell is N times larger and its zone N times smaller. `supercell_matrix_2d(m11, m12, m21, m22)` builds M for an in-plane change that keeps the third vector.

`fold(fs, superlattice)` cuts the surface by the faces of the new zone and moves each triangle into it by a vector G' of the new reciprocal lattice:

$$ \mathbf{k} = \mathbf{k}' + \mathbf{G}', \qquad \mathbf{k}' \in \text{new zone}. $$

Every triangle keeps `face_label` (integer coordinates of G' in the new reciprocal basis) and `face_offset` (G' in Cartesian), so energies and velocities are still evaluated at the original k. `fold_classes(folded)` groups the labels into at most N folded copies (two G' that differ by an original reciprocal vector are the same copy). The folded surface has exactly the original area and the same electron count. Folding twice equals folding once into the final lattice (tested).

This is pure relabelling: bands are not coupled and no gaps open (CHANGES.md O2).

**Deformation.** `lattice.deformed(F)` maps every real-space vector r → F·r (strain, shear, rotation), so reciprocal vectors map by F⁻ᵀ. `tb.on_lattice(deformed)` keeps the same hoppings on the deformed vectors, which gives ε'(k) = ε(Fᵀk): the new Fermi surface is the old one mapped by F⁻ᵀ and sits in the new zone. Hoppings that change with distance are not modelled.

**Change of basis.** `lattice.with_basis(U)` (U integer, det = ±1) gives other primitive vectors for the same lattice. The zone and everything computed from it are unchanged (tested); this is a consistency check rather than a physical transformation.

### 3.7 Plotting (`plotting.py`)

`draw_zone(ax3d, bz)`, `draw_surface(ax3d, fs, by=None | "label" | "velocity" | array)`, `equal_3d(ax3d, radius)`, `draw_cut(ax2d, fs, bz, normal, offset, by="label")` for a k_z = 0 cut with the zone section. See `showcase/make_showcase.py` for complete examples.

## 4. Checks you can rely on

All in `tests/`, run on the five .cif files where relevant:

- A·Bᵀ = 2π·1; conventional vectors are integer combinations of the primitive ones;
- zone volume = (2π)³ / cell volume, confirmed by Monte Carlo to 2%; 14 faces; Γ inside;
- `reduce` lands inside, differs by an integer reciprocal vector, and gives the closest image (brute force over 343 images);
- zone independent of the choice of primitive vectors;
- tight-binding periodic under any G; analytic gradient equals finite differences;
- Fermi surface inside the zone; vertices on the iso-energy to 0.2% of the bandwidth; velocities normal to the surface (median |cos| > 0.9999); area converged to 0.2%; same area in the cell and in the zone; sphere of radius r has area 4πr² to 1%;
- folding: area kept, all triangles in the new zone, energies still on the surface, at most N copies, folding twice = once;
- deformation: ε(Fᵀk) = level on the deformed surface; electron count unchanged.

## 5. Limits

- One band at a time. Several bands: call `fermi_surface` once per band.
- No gap opening in folding (needs a coupled Hamiltonian).
- Hoppings do not change with deformation.
- Marching cubes can miss pockets smaller than about two grid steps; raise `resolution`.
- Triangles cut by a zone face are kept whole, so they stick out of the zone by less than one grid step. Areas and weights are exact; only plots show it.
- No symmetry reduction (irreducible zone). The full zone is always used.

## 6. Files

| Path | Content |
| --- | --- |
| `brillouinzone/lattice.py` | `BravaisLattice`, `Crystal`, `Shell` |
| `brillouinzone/zone.py` | `BrillouinZone` |
| `brillouinzone/tightbinding.py` | `TightBinding`, `FunctionDispersion` |
| `brillouinzone/fermisurface.py` | `FermiSurface`, `fermi_surface`, `move_faces_into_zone`, `level_for_electrons` |
| `brillouinzone/folding.py` | `fold`, `fold_classes`, `supercell_matrix_2d` |
| `brillouinzone/plotting.py` | Matplotlib helpers |
| `tests/` | 44 tests |
| `showcase/` | `make_showcase.py`, `SHOWCASE.md`, `figures/` |
| `notes/check_2024_rotation_bug.py` | Reproduces CHANGES.md B1 |
| `m2_2024/` | The 2024 code, unchanged |

## 7. Relation to the 2024 code

| 2024 (`m2_2024/brillouinzone/`) | Now |
| --- | --- |
| `prim = SpacegroupAnalyzer(s).get_primitive_standard_structure()` | `Crystal.from_cif(path).lattice` |
| `prim.lattice.get_brillouin_zone()` | `lattice.bz.faces` |
| `generate_point_cloud` + `Delaunay(...).find_simplex(k) >= 0` | `lattice.bz.contains(k)` |
| `get_Gvectors` + `translation_to_1stBZ(prim, k)` | `lattice.bz.reduce(k)` |
| `translation_to_1stBZ_respecting_faces` | `move_faces_into_zone(vertices, faces, lattice)` |
| `BandStructure_FractionalSpace.marching_cube` (with the 90° rotation) | `fermi_surface(dispersion, level, resolution)` |
| Dispersion strings with hand-typed a, b, c | `TightBinding.from_shells(lattice, {...})` |
| `kf`, `dkf`, `vf` | `fs.vertices`, `fs.vertex_weights`, `fs.velocities` |
| (none) | `fold`, `lattice.supercell`, `lattice.deformed`, `level_for_electrons` |
