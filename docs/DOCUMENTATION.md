# `brillouinzone`: documentation

`brillouinzone` builds Brillouin zones and Fermi surfaces from a .cif file, and transforms them: folding into a new periodicity, deforming the lattice, changing the primitive basis. It is the December 2026 rewrite of the Brillouin zone part of the 2024 M2 code (`m2_2024/`). What changed and why is in `CHANGES.md`; what it can do, with figures, is in `showcase/SHOWCASE.md`.

## 1. Install and run

```bash
pip install -e .            # numpy, scipy, scikit-image, matplotlib, pymatgen
pip install pytest
pytest                      # 55 tests, a few seconds
python showcase/make_showcase.py   # regenerates showcase/SHOWCASE.md and its figures
```

To learn the package step by step, use the notebooks in `tutorials/` (setup in `tutorials/README.md`). They follow sections 3.1 to 3.6 in order, with exercises, and rebuild every showcase figure.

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
| Energies | Whatever unit you type (the showcase uses meV); the package converts nothing. A model can be typed as ratios to an energy scale: the builders take `scale=`, every number typed (hoppings, onsite, `with_onsite`) is in units of `scale`, every number returned (`energy`, `velocity`, `band_range`, `tb.t`, `tb.onsite`) is absolute. `scale` is 1 by default (CHANGES.md C17). |
| Dispersion | ε(k) = onsite + Σ_R t_R cos(k·R), summed over every hopping vector, R and −R both included. |
| Velocities | ∇_k ε in energy × Å, from ∂cos(k·R)/∂k = −R sin(k·R) (chain rule, section 3.4). Divide by ħ for a velocity. |
| Electron count | 2 × (fraction of the zone with ε < level): one spin-degenerate band holds 0 to 2 electrons per primitive cell. |
| Names | Outside libraries are written with their full names in the code (`pymatgen.core.Structure`, `skimage.measure.marching_cubes`, `scipy.spatial.ConvexHull`); only `np` and `plt` are abbreviated. Attributes that hold pymatgen objects start with `pmg_`. Every other name is defined in this package. |

Converting a 2024 dispersion string: a term `t*(cos(k·R1) + cos(k·R2) + cos(k·R3))` that lists each ±R once becomes shell value `t/2`. Cuprate strings `-2*t*(cos(a*kx)+cos(b*ky))`, `-4*tp*cos(a*kx)*cos(b*ky)`, `-2*tpp*(cos(2a kx)+cos(2b ky))` become shell values −t, −t', −t''. Watch the sign of μ: PdCoO2 strings had `mu + ...` (onsite = +μ), cuprate strings `-mu - ...` (onsite = −μ). The 2024 parameters were ratios to an energy scale (−789 meV for PdCoO2, 420 and 160 meV for the cuprates): pass that scale with `scale=` and type the ratios, e.g. `from_shells(lattice, {s: t / 2 for s, t in old.items()}, onsite=-0.35, scale=-789.0)`.

## 3. How it works

### 3.1 From .cif to lattice (`lattice.py`)

`Crystal.from_cif(path)` is a classmethod: called on the class with a path, it reads the file and returns `Crystal(pmg_structure)`. In all:

1. reads the file with pymatgen (`pymatgen.core.Structure.from_file`);
2. finds the space group (`pymatgen.symmetry.analyzer.SpacegroupAnalyzer`, `symprec=0.01` by default) and takes the conventional standard cell;
3. finds the primitive cell of that structure with `get_primitive_structure()`, which keeps the Cartesian frame;
4. LLL-reduces the primitive vectors (short and nearly orthogonal: small integer searches, regular Fermi-surface grids) and makes the basis right-handed.

The result:

| Attribute | What it is |
| --- | --- |
| `crystal.lattice` | Primitive lattice, a `BravaisLattice`. Everything else in the package uses it. |
| `crystal.conventional` | Conventional lattice, a `BravaisLattice`, same frame |
| `crystal.spacegroup`, `crystal.formula`, `crystal.name`, `crystal.n_atoms_primitive` | Labels |
| `crystal.pmg_conventional` | pymatgen `Structure` of the conventional cell, with its atoms. Its `.lattice` is a pymatgen `Lattice`, not a `BravaisLattice`; use it for the cell constants (`.lattice.a`, `.lattice.c`). |
| `crystal.pmg_primitive` | pymatgen `Structure` of the primitive cell, before the LLL reduction |

`BravaisLattice` methods for real-space vectors: `to_cartesian(n)` (n·A), `to_fractional(r)` (the coordinates f with r = f·A, for any Cartesian r; whole numbers exactly when r is a lattice vector), `lattice_vectors(max_length)`, `shells(max_length)`, `is_sublattice_of(other)`, and `points_in_cell(cell)`: the N lattice points inside one cell of a larger cell of the same lattice (N = volume ratio), e.g. the centring vectors of the conventional cell, `crystal.lattice.points_in_cell(crystal.conventional)`.

Why not `get_primitive_standard_structure()` as in 2024: its orientation changed between pymatgen versions (CHANGES.md B7).

### 3.2 Neighbour shells, and how they replace the explicit tight-binding formula

**What a shell is.** In a Bravais lattice every site has the same surroundings. Stand on one site and list the vectors R that point to every other site: these are the lattice vectors, all the integer combinations R = n₁a₁ + n₂a₂ + n₃a₃. There are infinitely many, but they come in groups of equal length: the nearest neighbours, then the next-nearest, and so on. Each group is a *shell*. Shell 1 is the set of nearest neighbours, shell 2 the next-nearest, etc. Three primitive vectors are enough to define the lattice, but a site has many neighbours, which is why a shell usually holds more than three vectors.

PdCoO2 (`CoPdO2.cif`, one Pd per primitive cell, the Pd sites forming stacked triangular layers):

| Shell | Length (Å) | Vectors | Where |
| --- | --- | --- | --- |
| 1 | 2.8634 = a | 6 | in-plane nearest neighbours (the hexagon around a site) |
| 2 | 4.9595 = √3 a | 6 | in-plane next-nearest |
| 3 | 5.7268 = 2a | 6 | in-plane third neighbours |
| 4 | 6.1829 | 6 | nearest sites in the layers above and below |
| 5 | 6.8137 | 6 | next sites between layers |
| 6 | 7.3909 | 12 | between layers |
| 7 | 7.5758 = √7 a | 12 | in-plane fourth neighbours |

`lattice.shells(max_length)` builds this list from the .cif lattice, up to `max_length` Å. Each `Shell` has `index` (1 = nearest), `length`, `size` (number of vectors), `vectors` (the Cartesian R, in Å) and `n` (the integers n₁, n₂, n₃ of each R). Vectors of equal length always share a shell. If two sets that are not related by symmetry happen to have the same length (possible in low-symmetry crystals), split them by hand with `TightBinding.from_vectors`.

**Why vectors come in ± pairs, and why t becomes t/2.** A single-band tight-binding dispersion is

$$ \varepsilon(\mathbf{k}) = \text{onsite} + \sum_{\mathbf{R}} t_{\mathbf{R}} \cos(\mathbf{k}\cdot\mathbf{R}), $$

where the sum runs over every neighbour R the electron can hop to. If it can hop to R it can hop to −R with the same amplitude. Both are in the shell, and cos(k·R) = cos(−k·R), so the pair contributes 2 t_R cos(k·R). The 2024 strings wrote each pair once. The 2024 nearest-neighbour term, written in the frame used here (nearest neighbour along x),

    t * ( cos(a kx) + cos(a kx/2 + √3 a ky/2) + cos(a kx/2 − √3 a ky/2) )

lists 3 of the 6 vectors of shell 1. Summing over all 6 vectors with the value t/2 gives exactly the same function:

    sum over the 6 R of shell 1 of (t/2) cos(k·R)  =  2 × (t/2) × (the 3 cosines above)

So `TightBinding.from_shells(lattice, {1: t/2})` is the 2024 term, with no approximation (tutorial 2 checks it to machine precision, about 10⁻¹³ meV for t = −100 meV). The rule is general: one 2024 parameter = one shell, with the value t_old/2 (CHANGES.md C7).

**What replaces the explicit formula.** In 2024 each cosine was typed by hand, with a, c and √3 written into the string. Now the code asks the lattice for the vectors of each shell and builds the sum itself. The physics (which neighbours, which hopping values) is the same; only the origin of the vectors changes. Because they come from the same lattice as the Brillouin zone, the dispersion cannot be rotated or scaled differently from the zone, which is what went wrong in 2024 (CHANGES.md B1).

The 2024 PdCoO2 model has six parameters: t, t′, t″, t‴ in the plane and t_z, t_z′ between layers. They are shells 1, 2, 3, 7, 4 and 5, so the model sums over 6 + 6 + 6 + 12 + 6 + 6 = 42 vectors. Shell 6 gets no hopping because the 2024 model had none there. For a tetragonal cuprate, shell 1 holds the 4 vectors (±a, 0, 0) and (0, ±a, 0), so −2t(cos a kx + cos a ky) is the shell value −t.

**Which sites the shells connect.** Shells are lattice vectors, so they join a site to its copies in other cells. That is right for a band that lives on one atom per primitive cell (Pd in PdCoO2, Cu in the cuprates). A band with two atoms per cell (diamond silicon, for example) needs a matrix Hamiltonian, which the package does not do (section 5).

Tutorial 2 (`tutorials/02_shells_and_tight_binding.ipynb`) builds all of this step by step.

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

`TightBinding(lattice, n, t, onsite, scale=1.0)` stores hoppings by integer coordinates n (R = n·A). Builders:

- `TightBinding.from_shells(lattice, {shell_index: t, ...}, onsite, scale=1.0)`: the same t on every vector of a shell;
- `TightBinding.from_vectors(lattice, [(n, t), ...], onsite, scale=1.0)`: explicit vectors; −R is added for each R given alone.

**Energy scale.** The values typed (t and onsite) are in units of `scale`; the model stores `tb.t = scale × t` and `tb.onsite = scale × onsite` and returns absolute energies. A cuprate with t = 420 meV and t′/t = −0.19 is `from_shells(lattice, {1: -1.0, 2: 0.19}, scale=420.0)`. `tb.scale` keeps the scale; `on_lattice` keeps it too, and `with_onsite(value)` takes the value in units of `scale`, like the builders. `describe()` prints every value twice, in units of the scale and absolute.

Methods: `energy(k)`, `velocity(k)` (analytic gradient), `band_range()`, `describe()` (table of |R|, number of vectors, t), `on_lattice(other)` (same hoppings on a deformed lattice), `with_onsite(value)`.

**The velocity formula.** For one term, k·R = k_x R_x + k_y R_y + k_z R_z, so ∂(k·R)/∂k_x = R_x, and the chain rule gives ∂/∂k_x [t cos(k·R)] = −t sin(k·R) R_x. With the three components and the sum over R: ∇ε = −Σ_R t_R R sin(k·R). This is the standard tight-binding gradient, and v = ∇ε/ħ is the semiclassical band velocity (Ashcroft and Mermin, *Solid State Physics*, chapters 10 and 12). The code line `-(np.sin(k @ R.T) * t) @ R` computes it for all k at once: `k @ R.T` is the table of every k·R, `* t` weights each column by its hopping, `@ R` multiplies by R and sums. It is checked against finite differences in the tests (`test_tight_binding_periodic_and_gradient`) and in tutorial 2, and on every Fermi surface the velocity is perpendicular to the surface (`normal_alignment`, median above 0.9999).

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
| `normal_alignment()` | One number per triangle: the absolute value of the cosine of the angle between the triangle's normal and the velocity there. The velocity must be perpendicular to the surface, so every value should be close to 1. This check exposed the 2024 rotation bug (CHANGES.md B1) |
| `filling`, `electrons_per_cell()` | Fraction of the zone below the level; 2 × filling |
| `slice(normal, offset)` | Line segments where the plane k·normal = offset cuts the surface (default: the plane k_z = 0). Used to draw 2D cuts (`plotting.draw_cut`). It does not change the surface |
| `face_label`, `face_offset` | Set by folding (see 3.6) |

`level_for_electrons(dispersion, electrons, resolution)` gives the level at which the band holds a given number of electrons per primitive cell.

**Choosing the resolution.** `resolution` is the number of grid points per reciprocal vector. The area error falls like (h/r)², where h = |b|/resolution and r is the smallest radius of curvature of the surface. It is below 1% when r is at least about 8 grid steps (showcase, section 7). For PdCoO2 the area changes by less than 0.2% between 48 and 80. A 64³ grid takes about 0.2 s.

### 3.6 Transformations (`lattice.py`, `folding.py`)

**New periodicity (folding).** `lattice.supercell(M)` returns the lattice with primitive vectors M·A (M integer, N = |det M|). Its cell is N times larger and its zone N times smaller. `supercell_matrix_2d(m11, m12, m21, m22)` builds M for an in-plane change that keeps the third vector.

`fold(fs, superlattice)` cuts the surface by the faces of the new zone and moves each triangle into it by a vector G' of the new reciprocal lattice:

$$ \mathbf{k} = \mathbf{k}' + \mathbf{G}', \qquad \mathbf{k}' \in \text{new zone}. $$

Every triangle keeps `face_label` (integer coordinates of G' in the new reciprocal basis) and `face_offset` (G' in Cartesian), so energies and velocities are still evaluated at the original k. After several folds, `face_offset` is the total vector and `face_label` belongs to the last fold only. `fold_classes(folded)` groups the triangles into at most N folded copies: two triangles are the same copy when their total G' differ by a reciprocal vector of the original lattice, the one before the first fold (CHANGES.md F1). The folded surface has exactly the original area and the same electron count. Folding twice equals folding once into the final lattice (tested).

This is pure relabelling: bands are not coupled and no gaps open (CHANGES.md O2).

**Deformation.** `lattice.deformed(F)` maps every real-space vector r → F·r (strain, shear, rotation), so reciprocal vectors map by F⁻ᵀ. `tb.on_lattice(deformed)` keeps the same hoppings on the deformed vectors, which gives ε'(k) = ε(Fᵀk): the new Fermi surface is the old one mapped by F⁻ᵀ and sits in the new zone. Hoppings that change with distance are not modelled.

**Change of basis.** `lattice.with_basis(U)` (U integer, det = ±1) gives other primitive vectors for the same lattice. The zone and everything computed from it are unchanged (tested); this is a consistency check rather than a physical transformation.

### 3.7 Plotting (`plotting.py`)

`draw_zone(ax3d, bz)`, `draw_surface(ax3d, fs, by=None | "label" | "velocity" | array)`, `equal_3d(ax3d, radius)`, `draw_cut(ax2d, fs, bz, normal, offset, by="label")` for a k_z = 0 cut with the zone section. `k_path(points, labels)` and `draw_bands(ax2d, model, path, level=None, fold_into=None)` for band-structure plots, with or without folding (3.8). `draw_folded_panels` (four cuts of folded surfaces) and `draw_section` (a cut by any coordinate plane), 3.8. See `showcase/make_showcase.py` for complete examples.

Real-space cells: `draw_cell(ax3d, A, origin)` draws the cell spanned by the rows of `A`. `draw_primitive_in_conventional(ax3d, crystal, pieces=False)` shows the conventional cell as N primitive cells: drawn whole from the N lattice points of the conventional cell (`pieces=False`), or cut into the parts that fill the conventional cell, one colour per primitive cell (`pieces=True`, pieces from `primitive_pieces(lattice, cell)`; each colour adds up to one primitive volume, tested). Tutorial 1, section 4b.

### 3.8 Reconstruction with gaps (`reconstruction.py`, first prototype)

What it is for: a new periodicity (magnetic order, charge order...) folds the band into an N times smaller zone, and the order opens gaps where the folded copies cross. `fold` (3.6) only does the folding. This module does both. Physics and choices: the design page "Design: Fermi surface reconstruction with gaps" and CHANGES.md R12, C18-C22.

**Step 1, the new lattice.** Either `lattice.supercell(M)` as in 3.6, or from the ordering vector:

```python
import fractions
third = fractions.Fraction(1, 3)
new = bzp.superlattice_from_ordering(crystal.lattice, [(third, third, 0)], basis=crystal.conventional)
```

`basis=crystal.conventional` means q is written in the reciprocal basis of the conventional (hexagonal) cell, as in papers. The function looks for every lattice vector R with q·R a multiple of 2π, which is the definition of the new lattice, using integers only, and returns it with short vectors (`reduced_basis`, C19).

**Step 2, the Q_j.** `Q = bzp.ordering_vectors(crystal.lattice, new)`. `Q.N` is N; `Q.numerators` (integers) over N are the fractional coordinates in the original reciprocal basis, exactly; `Q.cartesian` in Å⁻¹; Q_1 = 0. Printing `Q` shows the fractions, e.g. `(0, 0, 0), (-2/3, -1/3, -1/3), (2/3, 1/3, 1/3)`.

**Step 3, the coupling.** `gap = bzp.IsotropicGap(20.0)`: Δ = 20 (in the units of the dispersion, here meV) between every pair of coupled states. Where two copies cross, they split by 2Δ.

**Step 4, H and its bands.** `rec = bzp.Reconstruction(tb, new, gap)`. For k in the new zone,

$$ H_{ij}(\mathbf{k}) = \varepsilon(\mathbf{k}+\mathbf{Q}_i)\,\delta_{ij} + (1-\delta_{ij})\,\Delta. $$

`rec.hamiltonian(k)` returns these matrices, shape (..., N, N). `rec.bands(k)` their eigenvalues in ascending order (`numpy.linalg.eigh`), shape (..., N): band 0 is the lowest. `rec.on_grid(64)` does this once on the grid of the new zone and keeps the result. `rec.level_for_electrons(1.0)` finds the Fermi level for 1 electron per *original* cell, counting all bands.

**Step 5, the Fermi surfaces.** `surfaces = rec.fermi_surfaces(mu)`: a list with one ordinary `FermiSurface` per band that crosses `mu`, each with `band_index`. They live in the new zone, and everything of 3.5 and 3.7 works on them (`area`, `velocities`, `normal_alignment`, `draw_cut`...). The velocity of band b is Σ_j |ψ_bj|² v(k + Q_j), from the eigenvector ψ_b (Hellmann-Feynman theorem).

**Band-structure plot.** `path = bp.k_path(points, labels)` with Cartesian points (e.g. `np.array([(0, 0, 0), (0.5, 0, 0), (1/3, 1/3, 0), (0, 0, 0)]) @ crystal.conventional.B` for Γ-M-K-Γ), then `bp.draw_bands(ax, tb, path)` (one band), `bp.draw_bands(ax, tb, path, fold_into=new)` (folded copies, no gap) or `bp.draw_bands(ax, rec, path, level=mu)` (reconstructed). Showcase section 8 has the full example.

**The standard view of folded surfaces** (C23). `fig, axes = bp.draw_folded_panels(rec.fermi_surfaces(mu), rec.lattice, original=bzp.fermi_surface(tb, level))` draws four cuts: top row k_z = 0 and the top of the new zone (both k_x-k_y), bottom row k_y = 0 (k_x-k_z) and k_x = 0 (k_y-k_z); `ky=` and `kx=` move those two planes, e.g. through pockets off the axes. Each has the new zone in black, the original zone in grey, the original surface dotted and one colour per band. It also accepts the result of `fold`. For a single cut by any coordinate plane: `bp.draw_section(ax, "xz", 0.0, fs=..., bz=...)`.

## 4. Checks you can rely on

All in `tests/`, run on the five .cif files where relevant:

- A·Bᵀ = 2π·1; conventional vectors are integer combinations of the primitive ones;
- zone volume = (2π)³ / cell volume, confirmed by Monte Carlo to 2%; 14 faces; Γ inside;
- `reduce` lands inside, differs by an integer reciprocal vector, and gives the closest image (brute force over 343 images);
- zone independent of the choice of primitive vectors;
- tight-binding periodic under any G; analytic gradient equals finite differences;
- Fermi surface inside the zone; vertices on the iso-energy to 0.2% of the bandwidth; velocities normal to the surface (median |cos| > 0.9999); area converged to 0.2%; same area in the cell and in the zone; sphere of radius r has area 4πr² to 1%;
- cells: the conventional cell holds as many lattice points as the volume ratio, and its primitive pieces add up to one primitive volume per colour and fill it exactly;
- folding: area kept, all triangles in the new zone, energies still on the surface, at most N copies, folding twice = once;
- deformation: ε(Fᵀk) = level on the deformed surface; electron count unchanged;
- reconstruction (`tests/test_reconstruction.py`): exactly N vectors Q_j, closed under addition, all reciprocal vectors of the new lattice; the 120° order gives N = 3 and |Q| = 4π/(3a); H Hermitian; bands identical in every new zone; Δ = 0 gives exactly the sorted folded copies; splitting 2Δ at a crossing; electron count kept; velocities normal to the surfaces and equal to finite differences; band plot with and without folding.

## 5. Limits

- One band at a time. Several bands: call `fermi_surface` once per band.
- Gaps: only an isotropic gap so far (3.8), no spin, no k-dependent gap.
- With Δ = 0, `Reconstruction.fermi_surfaces` cuts the corners where folded copies cross: total area about 2.5% low at resolution 48, converging with the grid. Use `fold` for the gapless case.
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
| `brillouinzone/reconstruction.py` | `superlattice_from_ordering`, `ordering_vectors`, `reduced_basis`, `IsotropicGap`, `Reconstruction`, `ReconstructedBand` |
| `brillouinzone/plotting.py` | Matplotlib helpers, including `k_path` and `draw_bands` |
| `tests/` | 72 tests |
| `showcase/` | `make_showcase.py`, `SHOWCASE.md`, `figures/` |
| `tutorials/` | Six notebooks with exercises (`README.md` for setup) |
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
