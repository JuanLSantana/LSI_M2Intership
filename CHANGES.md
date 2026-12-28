# Change registry

This file records every change made to the M2 code, every bug found in the 2024 code and how it was handled, and every decision that changes behaviour. Entries are numbered so they can be referred to from the code and the documentation:

- **R**: repository and file organisation
- **B**: bugs or problems found in the 2024 code
- **C**: design changes in the rewrite
- **O**: open questions found along the way
- **F**: bugs found in the rewrite itself, after it was merged

The 2024 code itself (`m2_2024/`) has not been edited. Everything new is in `brillouinzone/`, `tests/`, `showcase/`, `tutorials/`, `notes/` and `docs/DOCUMENTATION.md`.

## Log

| Date | Entries | What |
| --- | --- | --- |
| 2026-12-28 | R13, C23 | Four-panel view of folded surfaces (`draw_folded_panels`), asked by JLo as the standard way to plot them; NCCO examples at Δ = 20 and 100 meV in the showcase; 3 tests |
| 2026-12-28 | R12, C18-C22, O2-O4 | First prototype of the reconstruction with gaps (design approved by JLo on 28 December, Steps 1 to 5, isotropic gap): new module `brillouinzone/reconstruction.py`, band-structure plot in `plotting.py`, 14 tests, showcase section 8 |
| 2026-12-21 | R11, C17 | After JLo's questions on tutorial 2: energy scale for tight-binding models (`scale=`), version 0.3.0; tutorial 2 explains units, the velocity formula and the bend of the cuprate contour in exercise 6 |
| 2026-12-21 | R10 | Package version 0.2.0; every tutorial prints which copy of the package it loaded; troubleshooting section for VS Code; fresh-install check on Python 3.12 to 3.14 |
| 2026-12-11 | R9, C15-C16 | After JLo's review of tutorial 1: outside libraries written with their full names, pymatgen attributes of `Crystal` renamed `pmg_...`; new drawing of the conventional cell as primitive cells; tutorials 0 and 1 extended |
| 2026-12-10 | R7-R8, C14, F1 | Tutorials with exercises; documentation section 3.2 rewritten and a broken table row fixed; imports moved to the top of each module; folded copies miscounted after folding twice, fixed |
| 2026-12-10 | R3-R6, B1-B9, C1-C13, O1-O3 | Rewrite of the Brillouin zone code as the `brillouinzone` package, with tests, showcase and documentation |
| 2026-12-10 | R1-R2 | Reorganisation of `TightBinding_Calculation.zip` into `m2_2024/` (code only), documents moved to `docs/` |

## R. Repository and files

**R1. Code-only archive of the 2024 work.** Every distinct script of `TightBinding_Calculation.zip` was copied, unchanged, into `m2_2024/` (core code, examples, secondary). Figures, measurement plots, decks, generated arrays, empty files and duplicates were left out. `m2_2024/path_map.tsv` gives the original location of every file. 290 MB became 0.6 MB.

**R2. Documents moved.** The report, the PyMatGen note and the defence slides moved from the repository root to `docs/`. `Brillouin_Zone_with_PyMatGen (2).pdf` was renamed `Brillouin_Zone_with_PyMatGen.pdf`.

**R3. New package `brillouinzone/`** at the repository root, installable with `pip install -e .` (`pyproject.toml`). It does not share code with `m2_2024/brillouinzone/`; the old folder is kept as a record.

**R4. Tests** in `tests/` (44 tests, run with `pytest`). They use the .cif files of `m2_2024/examples/cif_files/`.

**R5. Showcase** in `showcase/`: `make_showcase.py` computes everything and writes `SHOWCASE.md` and `figures/`.

**R6. Notes** in `notes/`: `check_2024_rotation_bug.py` reproduces bug B1 with the 2024 PdCoO2 strings.

**R7. Tutorials** in `tutorials/`: six Jupyter notebooks with exercises and solutions (Python basics; lattice from a .cif; shells and tight-binding; the zone; Fermi surfaces; transformations). They rebuild every showcase figure into `tutorials/my_figures/` (ignored by git). Stored without outputs to keep the repository light; all six were run end to end before committing. `tutorials/README.md` explains the setup. `pyproject.toml` gained an optional `tutorials` extra (JupyterLab), so `pip install -e ".[tutorials]"` installs everything. `.gitignore` gained `.ipynb_checkpoints/` and `tutorials/my_figures/`.

**R8. Documentation fixes** in `docs/DOCUMENTATION.md`, after questions from JLo:
- section 3.5: the row of `normal_alignment()` did not show, because the text "|cos|" contains the `|` that separates table columns. Rewritten in words. The row of `slice` was expanded;
- section 3.2 (neighbour shells) rewritten: what a shell is, why a site has many neighbours and not three, why vectors come in ± pairs and t becomes t/2, how one shell replaces one term of the explicit 2024 formula, the 42 vectors of the PdCoO2 model, and which bands it applies to;
- section 3.6: what `face_label`, `face_offset` and `fold_classes` mean after several folds (F1);
- section 1 and the file table point to the tutorials.

**R9. Tutorials after JLo's review of tutorial 1** (2026-12-11).
- Tutorial 0: how outside names are written (C15); `@classmethod` and `cls` explained with a worked example (`Circle2.from_diameter`).
- Tutorial 1: the `pmg_` attributes and how `crystal.lattice` differs from `crystal.pmg_conventional.lattice`; what `to_fractional` does for any vector, and why `lat.to_fractional(conv.A)` gives whole numbers; new section 4b with `points_in_cell` and `draw_primitive_in_conventional`; section 6 with full pymatgen names; exercise 8 (cuprate and fcc cells).
- Tutorials 2 to 5: `crystal.structure` → `crystal.pmg_conventional`; tutorial 4 writes `skimage.measure.marching_cubes` and `matplotlib.collections.LineCollection` in full.
- All six notebooks run end to end; the seven figures they rebuild are pixel-identical to `showcase/figures/`.

**R10. Install checks and troubleshooting** (2026-12-21), after tutorial 2 did not run in JLo's VS Code.
- Recheck: a fresh clone of the branch, installed with `pip install -e ".[tutorials]"` in new environments on Python 3.12, 3.13 and 3.14 with the newest libraries (numpy 2.5.5, scipy 1.18.1, pymatgen 2026.10.24, scikit-image 0.26.0, matplotlib 3.11.2): 54 tests pass and all six notebooks run.
- Version 0.2.0 (`brillouinzone/__init__.py`; `pyproject.toml` now reads the version from there). The renames of C15 break code written for 0.1.0, so the number marks the change.
- The first cell of every tutorial prints the package version and the file it was loaded from, which exposes the usual causes: the wrong Python kernel, an old copy installed without `-e`, or a kernel started before the files changed.
- `tutorials/README.md` has a section "If a notebook does not run" (symptom, cause, fix), with the VS Code settings.

**R11. Tutorials after JLo's questions on tutorial 2** (2026-12-21).
- Tutorial 2, section 5: new part "Units, and typing a model as t′/t" (the package converts no units; `scale=`; what goes in is in units of the scale, what comes out is absolute).
- Tutorial 2, section 6: where the sine in the velocity comes from, step by step with the chain rule, and what each part of the code line does.
- Tutorial 2, section 10, tutorials 4 and 5, `showcase/make_showcase.py` and `tests/conftest.py`: the 2024 models typed as ratios with `scale=` (C17) instead of multiplying each value by hand. The values are the same to the last bit: the seven figures regenerate byte-identical, and only the `describe()` table and the timing lines of `SHOWCASE.md` change.
- Tutorial 2, exercise 3: the cuprate model with t = 420 meV and t′/t = −0.19, typed with `scale=420.0`.
- Tutorial 2, exercise 6: the solution adds the square |k_x|, |k_y| ≤ π/a and a zoom on a grid 25 times finer, and explains why the ε = 0 contour bends near the black outline. JLo saw the contour curve near the zone boundary and asked whether it was a resolution problem. It is not: the band is mirror symmetric about k_x = π/a, so the contour crosses that line at a right angle (checked: v_x = 0 to 10⁻¹⁵ there), but the zone of the real body-centred tetragonal lattice, cut at k_z = 0, reaches |k_x| = (π/a)(1 + a²/c²) = 1.1036 π/a for Nd2CuO4, because its faces there belong to tilted reciprocal vectors such as (2π/a, 0, 2π/c). Between π/a and 1.1036 π/a the contour is the mirror image of the part inside, so it bends back. The marching-cubes cut at k_z = 0 agrees: largest |ε| on its points 0.008, 0.002 and 0.0006 (units of t) at resolutions 32, 64 and 128, with points out to the same 1.10 π/a edge at every resolution.
- `showcase/make_showcase.py`: `tb_pd.on_lattice(lat_s).with_onsite(tb_pd.onsite)` became `tb_pd.on_lattice(lat_s)`. The `with_onsite` call did nothing (`on_lattice` already keeps the onsite energy) and would have been wrong with C17, where `with_onsite` takes units of the scale.
- Version 0.3.0: the tutorials use `scale=`, which 0.2.0 does not have. The check line of every tutorial and `tutorials/README.md` now ask for 0.3.0 or newer.

**R12. Reconstruction with gaps, first prototype** (2026-12-28). Design page: "Design: Fermi surface reconstruction with gaps" (Claude Doc, 21 December 2026), approved by JLo for Steps 1 to 5 with an isotropic gap, on the PdCoO2 .cif file and hoppings (decisions D1 to D4 and D6 of that page).
- New module `brillouinzone/reconstruction.py`: `superlattice_from_ordering`, `ordering_vectors` / `OrderingVectors`, `reduced_basis`, `IsotropicGap`, `Reconstruction`, `ReconstructedBand`. No existing module was changed except `brillouinzone/__init__.py` (exports) and `brillouinzone/plotting.py` (two new functions at the end, C22).
- New tests `tests/test_reconstruction.py` (14 tests, numbered T1 to T8 as on the design page; 69 tests in all).
- Showcase section 8 and figure `08_reconstruction.png`. Figures 01 to 07 regenerate byte-identical.
- Not done yet, on purpose (D1): unfolded weights in plots, orbit areas, the k-dependent gap, spin, PdCrO2 itself, a tutorial. `ReconstructedBand.weights` exists because the velocity needs it.

**R13. Four-panel view of folded surfaces** (2026-12-28, asked by JLo as "the go-to way to plot folded surfaces"). New functions at the end of `brillouinzone/plotting.py` (C23); 3 new tests in `tests/test_reconstruction.py` (72 tests in all); showcase section 8, "The standard view: four cuts", with NCCO at Δ = 20 and 100 meV (figures `09_ncco_panels_delta20.png`, `09_ncco_panels_delta100.png`). Figures 01 to 08 regenerate byte-identical.

## B. Bugs and problems found in the 2024 code

**B1. Velocities evaluated on a rotated dispersion (the "90° rotation").**
*Where:* `m2_2024/brillouinzone/Overrides_for_testing.py`, `dispersion_grid` and `marching_cube`; same in `examples/3_fermi_surface_in_bz/Marching_Cubes_No_Surface_Fix.py`.
*What happened:* the PdCoO2 tight-binding strings were written with a nearest neighbour along y (`cos(a*ky)`), but pymatgen's frame puts it along x. The 2024 hopping vectors are therefore not lattice vectors of the .cif lattice, and the dispersion is not periodic on its zone. Rotating the grid by 90° before evaluating the energy fixed the surface, which is why it "worked for every dispersion" (for the tetragonal cuprates 90° is a symmetry, so nothing changed). But the Fermi points were mapped to k-space without the rotation and the velocities were evaluated with the unrotated function, so for PdCoO2 the velocities belong to a different point of the band.
*Evidence:* `notes/check_2024_rotation_bug.py` (2024 PdCoO2 parameters, t_z = 0.01, t_z' = 0.005, resolution 48):
- 2024 hopping vectors are lattice vectors: False as written, True after the 90° rotation;
- angle between the 2024 velocity and the correct one: median 5.2°, maximum 8.0°;
- in-plane speed: median error 6.0%;
- v_z, which drives c-axis transport: rms of the error 0.0202 against an rms v_z of 0.0701 (about 29%), correlation 0.959.
*Fix:* hoppings are now attached to integer lattice vectors read from the .cif lattice (C7). The energy, the surface and the velocities all come from one function, so they cannot disagree. Test: `test_velocity_normal_to_surface` (median |cos(normal, v)| > 0.9999).

**B2. Translating vertices tore triangles apart.**
*Where:* `translation_to_1stBZ` (all copies), called on marching-cubes vertices.
*What happened:* each vertex was moved into the first zone separately. Two ends of an edge on either side of a zone face moved by different reciprocal vectors, so triangles stretched across the zone, as the 2024 slides note ("faces screwed up"). Areas had to be computed before translating for this reason.
*Fix:* whole triangles are moved, by the vector that brings their centroid into the zone; shared vertices are duplicated when neighbouring triangles move differently (`move_faces_into_zone`, C8). Tests: `test_surface_inside_zone`, `test_area_same_in_cell_or_zone`.

**B3. The packaged class could not run.**
*Where:* `m2_2024/brillouinzone/brillouinzone.py`.
*What happened:* `translation_to_1stBZ` loops `for vertex in self.prim` (a pymatgen `Structure`, so it iterates over atoms, not zone vertices) and calls `self.generate_point_cloud(bz_vertices, n_points=...)` although the method takes only `n_points`. `translation_to_1stBZ_respecting_faces` calls `np.concatenate(scrambled_index, indexes[...])` with the wrong arguments and compares two arrays with `if not(...)`.
*Fix:* not ported; replaced by `BrillouinZone.reduce` and `move_faces_into_zone`.

**B4. Functions ignored their `cif_file` argument.**
*Where:* `BZ_mesh` and `fermi_surface` in `examples/3_fermi_surface_in_bz/Marching_Cubes_No_Surface_Fix.py` (and copies) overwrite the argument with `"cif_files/CoPdO2_Prim_Cell.cif"`.
*Fix:* `Crystal.from_cif(path)` is the only entry point; nothing is hard-coded.

**B5. Grid points counted twice on the period boundary.**
*Where:* `np.linspace(-0.5, 0.5, n)` in every fractional-space grid.
*What happened:* both ends of the period are sampled, so the boundary layer appears twice and surfaces crossing it are duplicated (the 2024 deck asks "repeated triangles?").
*Fix:* the grid is `arange(n)/n - 1/2` (no duplicate) and is closed by copying the first layer after the last (`np.pad(mode="wrap")`) only for marching cubes (C6).

**B6. Lattice constants typed by hand.**
*Where:* the cuprate and PdCoO2 parameter dictionaries (`"a": 2.86`, `"c": 17.87`, Nd-LSCO `"a": 3.75`...).
*What happened:* the 2024 deck records that Nd-LSCO results were wrong until a and c were taken from the .cif (a = 3.99 Å, c = 12.51 Å instead of 3.75 and 13.2).
*Fix:* every length comes from the .cif lattice; there is no separate a, b, c to type.

**B7. pymatgen's primitive cell orientation is not stable between versions.**
*What happened:* in 2024, `get_primitive_standard_structure()` gave PdCoO2 primitive vectors with c along z (as printed in the PyMatGen note). pymatgen 2026.12.3 returns them in a different frame (first vector (6.015, -1.432, 0)), while the conventional standard cell is unchanged. Code that relies on the primitive standard frame silently changes orientation with the pymatgen version.
*Note (2026-12-21):* the version 2026.12.3 above is the one pymatgen reports in `pymatgen.core.__version__`; the installed distribution on PyPI is called 2026.10.24.
*Fix:* the package uses the conventional standard cell's frame and builds the primitive vectors in that frame (C2). Test: `test_primitive_is_in_conventional_frame`, `test_pdcoo2_nearest_neighbour_along_x`.

**B8. Points far from the zone were silently dropped, and translation was very slow.**
*Where:* `translation_to_1stBZ` (all copies).
*What happened:* only zone copies with |n_i| <= 4 are searched; a point outside them is never found and is left out of the result without a warning. Every copy needs a new Delaunay triangulation. Run on PdCoO2 with three points (one at Γ-like position, one shifted by 6 b1, one by 3 b2), the 2024 function returned 2 points and took 259 s.
*Fix:* `BrillouinZone.reduce` finds the nearest reciprocal lattice point for any k, with no range limit, vectorised (200,000 points in about 0.3 s). Tests: `test_reduce_lands_inside_and_differs_by_G`, `test_reduce_is_closest_image`.

**B9. "Marching cubes fails on small spheres" (log of 5 July 2024).**
*What happened:* not a bug in marching cubes. The area error grows like (h/r)² with grid step h and radius r. With the 2024 resolutions a small pocket spanned only 2 or 3 grid steps.
*Fix:* none needed; the showcase (section 7) gives the error table and the documentation gives a rule for choosing the resolution. Test: `test_small_sphere_area`.

## C. Design changes in the rewrite

**C1. No dependence on `cuprates_transport`.** The package uses numpy, scipy, scikit-image, matplotlib and pymatgen only. Its outputs are plain arrays (vertices, triangles, areas, vertex weights, velocities) for the group's new conductivity code. Nothing of the conductivity work was ported.

**C2. One Cartesian frame: pymatgen's conventional standard cell.** `Crystal` takes `get_conventional_standard_structure()`, then `get_primitive_structure()` on it (which keeps the frame), then an LLL reduction and, if needed, flips the third vector so the basis is right-handed. For hexagonal and rhombohedral crystals c is along z and the nearest in-plane neighbour along x. See B7.

**C3. `BravaisLattice` as the central object.** It holds the primitive vectors (rows of A), gives B with the 2π factor (A·Bᵀ = 2π·1), the zone, neighbour shells, and three transformations: `supercell(M)` (new periodicity), `deformed(F)` (strain, shear, rotation) and `with_basis(U)` (other primitive vectors, same lattice).

**C4. The zone as a set of inequalities.** The first zone is stored as the short list of reciprocal vectors G whose bisecting planes form its faces; k is inside when k·G <= |G|²/2 for all of them. This replaces the Delaunay triangulation of a point cloud interpolated between vertices. Face polygons for plotting still come from pymatgen's `get_wigner_seitz_cell`.

**C5. Reduction into the zone by nearest lattice point.** `reduce(k)` rounds k in an LLL-reduced reciprocal basis, then picks the closest of the 27 neighbouring lattice points (repeated until stable). It returns the integer coordinates n of the subtracted vector in the basis B, so k = k_reduced + n·B exactly.

**C6. Periodic fractional grid.** The dispersion is sampled on f in [-1/2, 1/2)³ in the reciprocal basis (one full period for any cell shape) and closed periodically for marching cubes. This keeps the 2024 fractional-space idea and removes B5.

**C7. Tight-binding convention.** ε(k) = onsite + Σ_R t_R cos(k·R), summed over all R in a shell, both R and −R. A 2024 string listing each ±R pair once, `t*(cos(k·R1)+cos(k·R2)+cos(k·R3))`, equals (t/2)·Σ over the 6 vectors, so **t_new = t_old / 2** for PdCoO2-style strings. For the 2024 cuprate strings (`-2*t*(cos(a*kx)+cos(b*ky))`, `-4*tp*cos*cos`, ...) the shell values are −t, −t', −t'', −t'''. The 2024 PdCoO2 strings had `+mu`, the cuprate ones `-mu`; set `onsite` accordingly. Overall energy scales (−789 meV, 420 meV, 160 meV) multiply everything.

**C8. Surfaces moved into the zone triangle by triangle.** See B2. A triangle cut by a zone face sticks out of the zone by less than one grid step; the total area is unchanged.

**C9. Velocities.** Analytic gradient for `TightBinding`; central finite differences (step 1e-5 Å⁻¹) for `FunctionDispersion` unless a gradient function is given. Units: energy × Å (divide by ħ for a velocity).

**C10. Folding (new).** `fold(fs, superlattice)` moves the triangles into the zone of a sublattice and records, per triangle, the vector it was moved by. `fold_classes` groups triangles into the |det M| folded copies. Energies and velocities of a folded surface are evaluated where the dispersion was computed, so they stay correct. Pure relabelling: no gaps are opened (O2).

**C11. Electron counting.** `FermiSurface.filling` (fraction of the grid below the level) and `level_for_electrons` (level for a given number of electrons per primitive cell, spin included). They checked the cuprate conversions: NCCO gives 1.172 electrons per Cu (x = 0.17) and Nd-LSCO 0.765 (p = 0.235).

**C12. Tests.** 44 tests: reciprocal relations, zone volume against Monte Carlo, reduction against brute force, basis independence, periodicity and gradients of tight-binding, surface inside the zone and on the iso-energy, velocity normal to the surface, area convergence, sphere area, folding (area kept, inside new zone, energies), double folding, deformation (ε(Fᵀk) on the new surface).

**C13. Showcase generated from code.** `showcase/make_showcase.py` regenerates every number and figure.

**C14. Imports at the top of every module.** `lattice.py`, `zone.py`, `fermisurface.py` and `plotting.py` had some `import` lines inside functions (pymatgen, scikit-image, matplotlib, and `BrillouinZone` / `fold_classes` from sibling modules). They now all sit at the top of their file, which is the Python convention and shows at a glance what each file depends on. Results are unchanged (a library is loaded once per session wherever the line is); `import brillouinzone` now loads pymatgen, scikit-image and matplotlib straight away: a few seconds the first time after a restart of the computer, about 0.5 s after that. All 44 tests pass.

**C15. Outside libraries written with their full names; pymatgen attributes start with `pmg_`.** Asked by JLo, so that it is clear at a glance what comes from pymatgen and what is ours.
- `lattice.py`, `zone.py`, `fermisurface.py`, `plotting.py` and `showcase/make_showcase.py` now write `pymatgen.core.Structure`, `pymatgen.core.Lattice`, `pymatgen.symmetry.analyzer.SpacegroupAnalyzer`, `scipy.spatial.HalfspaceIntersection`, `skimage.measure.marching_cubes`, `matplotlib.collections.LineCollection`, `mpl_toolkits.mplot3d.art3d.Poly3DCollection` in full. Only `np` (numpy) and `plt` (matplotlib.pyplot) stay abbreviated. The showcase's `skimage` import moved to the top of the script.
- **Renamed attributes (breaking):** `Crystal.structure` → `Crystal.pmg_conventional`, `Crystal.primitive_structure` → `Crystal.pmg_primitive`. The argument of `Crystal(...)` is now `pmg_structure`. Code that used `crystal.structure.lattice.a` must use `crystal.pmg_conventional.lattice.a`. The reason: `crystal.lattice` (ours, a `BravaisLattice`, primitive) and `crystal.structure.lattice` (pymatgen's `Lattice`, conventional) looked alike but are different objects.
- `Crystal.from_cif` has a docstring that explains `@classmethod` and `cls`.
- Results unchanged: the seven showcase figures regenerate pixel-identical and only the timing lines of `SHOWCASE.md` change (left as they were).

**C16. The conventional cell drawn as primitive cells (JLo's idea).**
- `BravaisLattice.points_in_cell(cell)` (`lattice.py`): the lattice points inside one cell of a larger cell of the same lattice, e.g. the centring vectors of the conventional cell: (0,0,0), (2/3,1/3,1/3), (1/3,2/3,2/3) for PdCoO2; the body centre for the cuprates; the three face centres for `Si.cif`. Searched over the integer box spanned by the cell's corners; the count is checked against the volume ratio.
- `plotting.draw_cell(ax, A, origin)`: draws any cell. `plotting.primitive_pieces(lattice, cell)`: intersects every primitive cell that overlaps the big cell with it (an interior point from `scipy.optimize.linprog`, the corners from `scipy.spatial.HalfspaceIntersection`) and says which of the N primitive cells each piece is a copy of, up to a vector of the big cell. `plotting.draw_primitive_in_conventional(ax, crystal, pieces=False|True)`: the N primitive cells drawn whole, or the conventional cell cut into their pieces, one colour each.
- Tests (10 new, 54 in all): `test_points_in_cell_are_the_centring_vectors` and `test_primitive_pieces_fill_the_conventional_cell` (each colour adds up to one primitive volume to 10⁻⁶), on the five .cif files.

**C17. Energy scale for tight-binding models (JLo's suggestion).**
- `TightBinding(...)`, `TightBinding.from_shells(...)` and `TightBinding.from_vectors(...)` take `scale=` (default 1). The hoppings and the onsite energy you type are in units of `scale`; the model stores `t = scale × value` and `onsite = scale × value` and everything it returns is absolute. So a model can be written as t = 1, t′/t, t″/t, ... with the energy unit given once.
- `tb.scale` keeps the scale. `on_lattice` keeps the scale and the absolute values (no rounding). `with_onsite(value)` now takes the value in units of `scale`, like the builders. With the default `scale=1` nothing changes for code written before.
- `describe()` prints the scale and every value twice, e.g. `t = +0.5 x scale = -394.5`.
- Test: `test_energy_scale` (55 tests in all).

**C18. The new period and the Q_j are computed exactly from integers (design section 2, Steps 1 and 2).**
- `superlattice_from_ordering(lattice, q, basis=None)` takes ordering vectors in fractional coordinates, read as exact fractions (`fractions.Fraction`; floats are converted with denominators up to 1000), optionally in the reciprocal basis of another cell (`basis=crystal.conventional` for the hexagonal setting). A lattice vector n·A belongs to the new lattice when f·n is an integer for every q (f: q in the original reciprocal basis). The vectors that pass in [0, L)³ plus L·e₁, L·e₂, L·e₃ (L the common denominator) are reduced to a basis by an integer Hermite normal form (`_hermite_basis`, Euclid's algorithm on rows, no rounding).
- `ordering_vectors(lattice, superlattice)` lists the N = |det M| vectors Q_j as integer numerators over N in the original reciprocal basis: the rows of inv(M)ᵀ = adj(M)ᵀ / det M combined with integer coefficients, one per distinct value modulo 1. Exactly N always come out (checked), Q_1 = 0 first, each replaced by its shortest equivalent for readable plots. Nothing is typed in Å⁻¹, so the Q_j follow any deformation of the lattice (design section 3).

**C19. Supercells get a short basis before their grid is used.** `reduced_basis(lattice)` returns the same lattice with LLL-reduced, right-handed vectors. Found while building the prototype: `superlattice_from_ordering` first gave M = [[1, 0, 1], [0, 1, 2], [0, 0, 3]] for the 120° order of PdCoO2, a correct but very skewed basis. On its fractional grid the Δ = 0 surfaces had an area 27% too large at resolution 48 (14% at 96) and vertices up to 73 meV off the Fermi level. With the reduced basis (M = [[−2, 1, 0], [1, −2, 0], [0, −1, 1]]) the error is −2.5% at 48 and −1.4% at 96, the remaining part being C21's corner cutting. `superlattice_from_ordering` returns a reduced lattice, and `Reconstruction` reduces whatever lattice it is given (its `lattice` attribute is that reduced copy; the lattice points are the same).

**C20. Isotropic gap only, as the first term of a shell expansion.** `IsotropicGap(delta, q=None)`: the same Δ between every pair of coupled states (all pairs by default; with `q`, only states differing by ±q). It is the R = 0 term of the k-dependent gap written as weights on neighbour shells that JLo proposed on 28 December (the next step, after review). H is filled from the upper triangle and completed by its conjugate transpose, so it is Hermitian whatever the coupling (design section 1, condition 1).

**C21. Diagonalise once, store eigenvalues only.** `Reconstruction.on_grid(resolution)` diagonalises H on the fractional grid of the new lattice (same grid as `fermi_surface`) with `numpy.linalg.eigh`, in chunks of 50,000 k points, and keeps only the eigenvalues (n₁, n₂, n₃, N). `fermi_surfaces(level)` runs marching cubes on each stored band with the same steps as `fermi_surface`; changing the level never diagonalises again. Eigenvectors are computed only at the vertices, for velocities (Hellmann-Feynman: v_b = Σ_j |ψ_bj|² v(k + Q_j), exact for a k-independent coupling, tested against finite differences). Those five lines of `fermi_surface` are repeated in `fermi_surfaces` rather than shared, to leave `fermisurface.py` untouched; they could be shared later. With Δ = 0 the sorted bands have sharp edges where copies cross, and marching cubes cuts those corners: the total area is 2.5% below the folded area at resolution 48, converging with the grid (test T5 allows 4%). With a gap the bands are smooth and the velocities are normal to the surfaces to better than 1 part in 10⁴.

**C22. Band-structure (spaghetti) plot, with and without folding (D4).** In `plotting.py`: `k_path(points, labels)` samples straight segments between Cartesian k points (distance in Å⁻¹, so slopes are velocities); `draw_bands(ax, model, path, level=None, fold_into=None)` draws one band (`TightBinding`), the N folded copies of a band without gap (`fold_into=superlattice`), or the N bands of a `Reconstruction`. Tested: the unfolded band is one of the folded copies, and Δ = 0 draws exactly the folded copies.

**C23. `draw_folded_panels`: four cuts of folded surfaces (JLo's layout).** Panels [0, 0] k_z = 0 (k_x, k_y), [0, 1] top of the new zone (k_x, k_y), [1, 0] k_y = 0 (k_x, k_z), [1, 1] k_x = 0 (k_y, k_z). JLo first asked for [0, 1] and [1, 0] the other way round, then swapped them the same day, before the merge, so that the top row holds the two k_x-k_y cuts and the bottom row the two cuts containing k_z. Each shows the new zone in black, the original zone in grey, the original surface as a dotted black line (lw 0.8) and the folded or reconstructed surfaces, one colour per band (`band_index`). It works with `Reconstruction.fermi_surfaces` and with `fold` (no gaps). Supporting functions:
- `ky=`, `kx=` (default 0) move the bottom-row planes, to cut through pockets that sit away from the axes. JLo asked for it to see the k_z dispersion of the NCCO (π/2, π/2) hole pockets, which the planes k_x = 0 and k_y = 0 never meet (they stay at least 0.29 Å⁻¹ away at Δ = 20 meV). The zone's own largest k_y is a corner (0.879 Å⁻¹ for NCCO), so the useful value is the pocket centre, π/(2a) = 0.398 Å⁻¹.
- `draw_section(ax, plane, value, fs, bz)`: a cut by any coordinate plane ("xy", "xz", "yz"), drawn in that plane's own axes. `draw_cut` only draws planes perpendicular to z and is unchanged.
- `chain_segments(segs)`: joins the segments of `FermiSurface.slice` into continuous lines. Needed because a dotted style on thousands of separate tiny segments restarts its pattern on each one and looks broken. Also the first step towards orbit areas (design Step 8).
- `zone_top(bz)`: where the k_z axis leaves the zone.
- "Top of the zone" is drawn one triangle height (about one grid step) below `zone_top`, and the value is printed in the panel title. Exactly at the face the plane met only half of the surface (the NCCO cut came out as broken dashes), because triangles cut by a zone face are moved whole to one side or the other (`move_faces_into_zone`).

## F. Bugs found in the rewrite

**F1. Folded copies counted against the wrong lattice after folding twice.**
*Where:* `brillouinzone/folding.py`, `fold` and `fold_classes`.
*What happened:* `fold` recorded as reference the lattice of the surface it was given. After a second fold that is the intermediate lattice, so `fold_classes` counted copies with respect to it, and used only the vector of the last fold. Folding PdCoO2 into 2 × 1 then 2 × 2 gave 2 copies, folding straight into 2 × 2 gave 3. Found while writing tutorial 5. Areas, positions, energies and velocities were right; only the copy labels (and the colours of `draw_surface(by="label")` and `draw_cut(by="label")`) were affected. Nothing in the showcase folds twice, so its figures were not affected.
*Fix:* `fold` keeps the lattice from before the first fold as reference, and `fold_classes` uses the total vector each triangle was moved by (`face_offset`). `test_fold_twice_equals_fold_once` now also checks that both routes give the same copies; it fails with the old code and passes with the new.

## Not ported from 2024

- Everything that needs `cuprates_transport` (conductivity, ADMR, the `BandStructure` subclass). Kept in `m2_2024/secondary/` for reference.
- ConvexHull re-meshing after translation (abandoned in 2024 itself).
- The irreducible-zone experiments and the high-symmetry band-diagram plots (`examples/1_bz_from_cif/Visualizing_High_Symm_Points_and_Clipping.py`). A simple band-structure plot now exists (`k_path`, `draw_bands`, C22), with points given by hand; pymatgen's `HighSymmKpath` is still not used, because its frame depends on the pymatgen version (B7).

## O. Open questions found along the way

**O1. PdCoO2 filling with the 2024 parameters.** With the 2024 PdCoO2 hoppings and μ = −0.35 the band holds 0.725 electrons per Pd at ε = 0, not 1. One electron per Pd needs ε_F = +569 meV with the same hoppings. Either μ in 2024 meant something else, or the fit needs revisiting.

**O2. Folding with gaps.** Real reconstruction opens gaps where folded sheets cross. That needs a coupling between k and k + Q (a matrix Hamiltonian). Not implemented; it is a physics choice.
*Update 2026-12-28:* first prototype with an isotropic gap (R12, C18-C22). Still open: k-dependent gap, spin, weights.

**O3. PdCrO2 magnetic cell.** The showcase uses the in-plane √3 × √3 cell of 120° order. The actual magnetic cell of PdCrO2, including its stacking along c, must be taken from the literature before folding for PdCrO2.
*Update 2026-12-28:* Takatsu et al. (2014, arXiv:1403.2804) give ordering vectors (1/3, 1/3, 0) and (1/3, 1/3, 1/2) in the hexagonal setting and a magnetic cell 2a + b, a + 2b, 2c; Hicks et al. (2015, arXiv:1504.08104) use a minimal 6-site cell. `superlattice_from_ordering` can now build the cell from those vectors; the full 3D cell is the next stage (D6).

**O4. Two √3 × √3 cells on the rhombohedral lattice.** The showcase's folding (section 5, M = [[1, 1, 0], [−1, 2, 0], [0, 0, 1]]) corresponds to the ordering vector (2/3, −1/3, 0) of the hexagonal setting, not to Takatsu's (1/3, 1/3, 0), which gives M = [[−2, 1, 0], [1, −2, 0], [0, −1, 1]]: the same in-plane cell with a different third vector. In the rhombohedral lattice these two vectors are not equivalent (their difference is not a reciprocal vector). For PdCoO2 both give the same areas (checked to 10⁻⁵), presumably because they are related by a symmetry of the crystal; this was not proved. Section 8 uses Takatsu's.
