# 2024 code (archive)

This is every distinct script from `TightBinding_Calculation.zip` (the 2024 working folder), sorted by topic. Figures, raw measurement plots, slide decks, generated arrays and outputs were left out, as were exact or whitespace-only duplicates and copies superseded by a later version. Files keep their original names; `path_map.tsv` lists the original location of each one.

Nothing here has been changed or re-run since 2024. Scripts open files with hard-coded relative paths (often `cif_files/...`), so most need their paths adjusted before running.

## Layout

| Folder | What it is | Needs `cuprates_transport`? |
| --- | --- | --- |
| `brillouinzone/` | Core BZ code, latest version (inner git repo, 19 Jul 2024) | `brillouinzone.py` and `Overrides_for_testing.py` do |
| `examples/cif_files/` | Inputs: PdCoO2 (conventional and primitive), Nd2CuO4 (NCCO), LaNdCuO4 (Nd-LSCO), Si | - |
| `examples/1_bz_from_cif/` | Reading a `.cif` with pymatgen, drawing the BZ, high-symmetry paths | 2 of 6 scripts |
| `examples/2_point_in_bz_and_translation/` | Point-in-BZ test (Delaunay), which BZ a point is in, translation to the first BZ | No |
| `examples/3_fermi_surface_in_bz/` | Fermi surfaces in arbitrary BZs: marching cubes on a rectangular grid, then in fractional space | 4 scripts, plus the 2 visualizers through `Overrides_for_testing` |
| `examples/4_early_exploration/` | First attempts at meshing (Wigner-Seitz meshes, griddata, point clouds) | 1 script |
| `secondary/conductivity_fractional_space/` | Housekeeping: conductivity from the fractional-space Fermi surface, compared with the rectangular-grid method | Yes |
| `secondary/transport_studies/` | Housekeeping: earlier ADMR, delafossite tight-binding fit, resistivity fits, Seebeck, plus the small digitised data they read | Yes |

## Core functions (`brillouinzone/translation_back_FBZ.py`)

- `get_Gvectors()`: reciprocal lattice vectors G = n1 b1 + n2 b2 + n3 b3, n from -4 to 4, shortest first.
- `generate_point_cloud(BZ)`: points spread between the BZ vertices, used to build a Delaunay triangulation for the inside test.
- `translation_to_1stBZ(prim, k_points)`: moves points into the first BZ of the primitive structure `prim`. Does not preserve point order.
- `translation_to_1stBZ_respecting_faces(prim, k_points)`: same, but returns points in their original order so a marching-cubes triangle list stays valid.

## Where the figures came from

- Sphere-like surface folded into the PdCoO2 BZ (`Complicated_FS_demonstration`): `examples/3_fermi_surface_in_bz/Marching_Cubes_No_Surface_Fix.py`.
- Translation demos (`Succesful_translation_to_1stBZ_5pts.pdf`): `examples/3_fermi_surface_in_bz/Marching_Cubes_Arbitrary_BZ.py` and `examples/2_point_in_bz_and_translation/All_as_functions.py`.

## Known issues

- `brillouinzone/brillouinzone.py` (the class version) calls its helpers with the wrong arguments and cannot run. Use the functions in `translation_back_FBZ.py`.
- `Overrides_for_testing.py` rotates the reciprocal basis by 90° before evaluating the dispersion. The likely cause is that the hand-written PdCoO2 tight-binding puts a nearest neighbour along y, while pymatgen's setting puts it along x. Velocities are evaluated without that rotation, so hexagonal results are suspect. `secondary/.../low_field_problem/Overrides_for_testing_no_rotation.py` is the same file with the rotation set to 0°.
- In the original folder, `CoPdO2_Conv_Cell.cif` was identical to `CoPdO2_Prim_Cell.cif`, and both `*_Symmetrized.cif` files were identical to `CoPdO2.cif`. Only `CoPdO2.cif` and `CoPdO2_Prim_Cell.cif` are kept.
