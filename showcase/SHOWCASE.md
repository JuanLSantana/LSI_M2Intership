# What the `brillouinzone` package can do

Every figure and number below is produced by `showcase/make_showcase.py` from the .cif files in `m2_2024/examples/cif_files/`. Run it again after any change to the package to refresh this page.

## 1. From a .cif file to the Brillouin zone

`Crystal.from_cif(path)` reads the file with pymatgen, finds the space group, and builds the primitive lattice in the frame of the conventional cell. The zone is the Wigner-Seitz cell of the reciprocal lattice.

| File | Formula | Space group | Atoms in primitive cell | Primitive volume (Å³) | Zone volume (Å⁻³) | Zone faces |
| --- | --- | --- | --- | --- | --- | --- |
| `CoPdO2.cif` | CoPdO2 | R-3m | 4 | 42.303 | 5.8636 | 14 |
| `Nd2CuO4.cif` | Nd2CuO4 | I4/mmm | 7 | 95.355 | 2.6013 | 14 |
| `LaNdCuO4.cif` | LaNdCuO4 | I4mm | 7 | 99.594 | 2.4906 | 14 |
| `Si.cif` | Si | Fm-3m | 1 | 13.954 | 17.7764 | 14 |

`Si.cif` is not diamond silicon: it is a one-atom face-centred cubic cell with a = 3.82 Å. It is kept as an fcc test case.

![Zones](figures/01_zones.png)

*First Brillouin zones of the four .cif files, with the reciprocal primitive vectors b1 (red), b2 (green), b3 (purple). PdCoO2 has the elongated rhombohedral zone; the body-centred tetragonal cuprates have a zone squashed along kz.*

## 2. Neighbour shells, read from the lattice

Hopping vectors are not typed by hand any more. `lattice.shells(max_length)` lists every lattice vector grouped by length, so a tight-binding model is just a hopping value per shell. For PdCoO2 (the Pd sites form the Bravais lattice, one Pd per primitive cell):

| Shell | Length (Å) | Vectors | Type | One vector (Å) |
| --- | --- | --- | --- | --- |
| 1 | 2.8634 | 6 | in-plane | (2.863, 0.000, 0.000) |
| 2 | 4.9595 | 6 | in-plane | (4.295, 2.480, 0.000) |
| 3 | 5.7268 | 6 | in-plane | (5.727, 0.000, 0.000) |
| 4 | 6.1829 | 6 | between layers | (1.432, 0.827, -5.958) |
| 5 | 6.8137 | 6 | between layers | (2.863, 1.653, 5.958) |
| 6 | 7.3909 | 12 | between layers | (4.295, 0.827, -5.958) |
| 7 | 7.5758 | 12 | in-plane | (7.158, 2.480, 0.000) |

The nearest neighbour lies along x in this frame. The 2024 tight-binding strings put it along y, which is where the unexplained 90° rotation came from (CHANGES.md, B1).

## 3. Bringing any k-point into the first zone

`bz.reduce(k)` returns the image of each point inside the zone and, optionally, the integer coordinates n of the reciprocal vector removed (k = k_reduced + n·B). It picks the closest reciprocal lattice point, which is the definition of the zone, instead of testing translated copies of the zone one by one as in 2024. Here 4000 random points from a box 9 × 9 × 3 Å⁻¹ wide: 100% land inside the zone, in 10.6 ms. 200,000 points take 0.45 s.

![Reduction](figures/02_reduce.png)

The same operation works on a whole surface, triangle by triangle, so the mesh stays intact. This redoes the 2024 'complicated Fermi surface' demonstration: a free-electron sphere larger than the zone, cut by the zone faces and folded back. Area before 30.8137 Å⁻², after 30.8137 Å⁻².

![Folded sphere](figures/03_sphere_into_zone.png)

## 4. Fermi surfaces from tight-binding models on the .cif lattice

**PdCoO2.** The 2024 parameters (from `admr_fracspace_method.py`: energy scale -789 meV, μ = -0.35, t = 1, t' = -0.0443, t'' = -0.1326, t''' = 0.0021, t_z = 0.01, t_z' = 0.005) converted to the new convention (shell value t_old / 2, see CHANGES.md C7), typed in units of the energy scale (`scale=-789.0`, CHANGES.md C17):

```
TightBinding 'PdCoO2, 2024 parameters': 42 hopping vectors, energy scale -789
  onsite = -0.35 x scale = +276.15
  |R| = 2.8634 A: 6 vectors, t = +0.5 x scale = -394.5
  |R| = 4.9595 A: 6 vectors, t = -0.022172 x scale = +17.494
  |R| = 5.7268 A: 6 vectors, t = -0.06628 x scale = +52.295
  |R| = 6.1829 A: 6 vectors, t = +0.005 x scale = -3.945
  |R| = 6.8137 A: 6 vectors, t = +0.0025 x scale = -1.9725
  |R| = 7.5758 A: 12 vectors, t = +0.0010357 x scale = -0.81718
```

At ε = 0 this gives 0.725 electrons per Pd, not 1. PdCoO2 should hold one electron per Pd, which needs ε_F = +569.1 meV with these hoppings (open question in the documentation). Surface at ε = 0: 24,136 triangles, area 5.3162 Å⁻², largest |ε| on a vertex 1.17 meV, median |cos(normal, velocity)| 0.99998.

![PdCoO2](figures/04_pdcoo2.png)

**Cuprates.** The in-plane hoppings of the 2024 NCCO (`admr_NCCO_0p17_Original.py`) and Nd-LSCO (`nd-lsco_0p24.py`) models, with their energy scales (420 and 160 meV), put on the body-centred tetragonal lattices of the .cif files, with a simple hopping between layers on the body-centre vectors (a/2, a/2, c/2). The 2024 cuprate models used a (cos kx − cos ky)² form factor between layers instead; that form can be written as a list of lattice vectors with `TightBinding.from_vectors` when needed.

| Model | Electrons per Cu | Doping p = n − 1 | Triangles | Area (Å⁻²) |
| --- | --- | --- | --- | --- |
| NCCO | 1.172 | +0.172 | 23,136 | 3.7295 |
| Nd-LSCO | 0.765 | -0.235 | 32,000 | 4.3755 |

The 2024 cuprate models write ε = −μ − 2t(cos kx a + cos ky a) − …, so the on-site term is −μ (the PdCoO2 model wrote +μ). Electrons are counted where ε < 0. The 2024 Nd-LSCO model was set for p = 0.24 (hole-doped) and NCCO for x = 0.17 (electron-doped). The counts above reproduce both, which checks the sign conventions and the conversion of the in-plane hoppings to shells.

![Cuprates](figures/05_cuprates.png)

## 5. Folding into a new periodicity

A change of periodicity is a supercell matrix M applied to the primitive vectors (A' = M·A). `lattice.supercell(M)` builds the new lattice from the same .cif lattice, and `fold(fs, new_lattice)` moves every triangle of the Fermi surface into the new, smaller zone. Each triangle remembers which copy it belongs to, so the folded sheets can be told apart, and velocities are still evaluated where the dispersion was computed.

| New periodicity | M (in-plane part) | det M | Zone volume ratio | Area before (Å⁻²) | Area after (Å⁻²) | Copies present |
| --- | --- | --- | --- | --- | --- | --- |
| √3 × √3 (120° order, PdCrO2-like) | [[1, 1], [-1, 2]] | 3 | 3.000 | 6.2694 | 6.2694 | 3 |
| 2 × 1 stripe | [[2, 0], [0, 1]] | 2 | 2.000 | 6.2694 | 6.2694 | 2 |
| 2 × 2 | [[2, 0], [0, 2]] | 4 | 4.000 | 6.2694 | 6.2694 | 3 |

The surface folded is the PdCoO2 one at one electron per Pd. The √3 × √3 cell is the in-plane period of 120° antiferromagnetic order on a triangular lattice, the kind of order PdCrO2 has below 37.5 K; its exact magnetic cell (including along c) still has to be checked before using it for PdCrO2.

![Folding](figures/06_folding.png)

*Colours mark the folded copies. The folded surface keeps the original area exactly and every piece is the original surface translated by a reciprocal vector of the new lattice.*

## 6. Deforming the lattice: the zone and the Fermi surface follow

`lattice.deformed(F)` applies a homogeneous deformation r → F·r to the lattice (strain, shear, rotation). Because hoppings are attached to lattice vectors, `tb.on_lattice(new_lattice)` gives the dispersion of the deformed crystal with the same hopping values, and its Fermi surface lives in the deformed zone. Here a 5% stretch along x, at the same Fermi level:

- zone volume 5.8636 → 5.5844 Å⁻³ (ratio 0.9524 = 1/1.05);
- electrons per Pd 1.0000 → 1.0000 (unchanged, as it must be with fixed hoppings);
- check: the new surface is the old one mapped by F⁻ᵀ, ε(Fᵀk) on the new vertices differs from ε_F by at most 1.20 meV.

Changing the hopping values with distance (for a realistic strain response) is the next step and is not done here.

![Deformation](figures/07_deformation.png)

## 7. Accuracy and the 2024 problems

Small spheres: the 2024 log (5 July 2024) noted that marching cubes 'miserably fails' on the area of a small sphere. The error is the grid step h being too coarse compared with the radius r; it falls as (h/r)² and is under 1% once r is about 8 grid steps:

| Radius (Å⁻¹) | Grid points per b | r / h | Area error |
| --- | --- | --- | --- |
| 0.1 | 32 | 1.5 | -16.91% |
| 0.1 | 64 | 3.1 | -4.44% |
| 0.1 | 128 | 6.1 | -1.11% |
| 0.25 | 32 | 3.8 | -2.94% |
| 0.25 | 64 | 7.6 | -0.72% |
| 0.25 | 128 | 15.3 | -0.18% |
| 0.6 | 32 | 9.2 | -0.49% |
| 0.6 | 64 | 18.3 | -0.12% |
| 0.6 | 128 | 36.7 | -0.03% |

Velocities: on every surface above the velocity is perpendicular to the surface to better than 1 part in 10⁴ (median). `notes/check_2024_rotation_bug.py` rebuilds the 2024 PdCoO2 calculation and shows what the 90° rotation did to the velocities; the numbers are in CHANGES.md (B1).

## 8. Reconstruction with gaps (first prototype)

`brillouinzone/reconstruction.py` builds, for each k of the new zone, the matrix H_ij(k) = ε(k + Q_i) δ_ij + Δ (i ≠ j) and diagonalises it (CHANGES.md R12, C18-C22). The new period comes from the ordering vector: `superlattice_from_ordering(lattice, [(1/3, 1/3, 0)], basis=crystal.conventional)` is the 120° order of PdCrO2 written in the hexagonal setting of Takatsu et al. (2014); the Q_j are generated exactly from it. Here the PdCoO2 lattice and hoppings are used to test the code, with an isotropic gap Δ = 20 meV (the model value of Sunko et al., 2020).

New lattice: M = [[-2, 1, 0], [1, -2, 0], [0, -1, 1]] (N = 3). Ordering vectors (fractional, original reciprocal basis): OrderingVectors(N=3: (0, 0, 0), (-2/3, -1/3, -1/3), (2/3, 1/3, 1/3)); |Q_2| = 1.4629 Å⁻¹ = 4π/(3a). Diagonalising on the 64³ grid of the new zone took 0.7 s. Fermi level for 1 electron per Pd: +561.9 meV with the gap, +569.1 meV without.

| Band | Electrons in it per new cell | Surface area (Å⁻²) | Median \|cos(normal, velocity)\| |
| --- | --- | --- | --- |
| 2 | 0.9355 | 4.4609 | 0.999976 |
| 3 | 0.0645 | 1.5602 | 0.999994 |

Full bands below ε_F: 1. Total electrons per original cell: 1.0000.

![Reconstruction](figures/08_reconstruction.png)

*Left: along Γ-M-K-Γ of the original zone, the original band (grey), its three folded copies ε(k + Q_j) without gap (blue, dashed) and the reconstructed bands (black). Centre: a short cut through a point where two folded copies cross exactly at ε_F; the gap of 2Δ = 40 meV opens there. Right: the folded surface (blue) and the reconstructed surfaces, one colour per band, in the new zone. With Δ = 0 the reconstructed bands are exactly the folded copies (test T5).*

### The standard view: four cuts

`draw_folded_panels(surfaces, new_lattice, original=...)` is the standard way to look at folded or reconstructed surfaces (CHANGES.md C23): top row k_z = 0 and the top of the new zone, bottom row k_y = 0 and k_x = 0, each with the new zone (black), the original zone (grey) and the original surface (dotted). Here NCCO (`Nd2CuO4.cif`, the 2024 hoppings of section 4) with the (π, π) order, q = (1/2, 1/2, 0) of the tetragonal cell, at the electron count of the unreconstructed band.

| Δ (meV) | ε_F (meV) | Electrons per new cell, band by band |
| --- | --- | --- |
| 20 | +1.4 | band 1: 1.9671, band 2: 0.3769 |
| 100 | -0.8 | band 1: 1.9941, band 2: 0.3499 |

![NCCO, Δ = 20 meV](figures/09_ncco_panels_delta20.png)

![NCCO, Δ = 100 meV](figures/09_ncco_panels_delta100.png)

*Band 1 (red): hole pockets around (π/2, π/2); band 2 (green): electron pockets around (π, 0) and the large sheet. From Δ = 20 to 100 meV the hole pockets shrink to small slivers. The hole pockets sit on the zone diagonals, away from the planes k_x = 0 and k_y = 0, so band 1 appears only in the top row.*


*Generated in 27 s.*
