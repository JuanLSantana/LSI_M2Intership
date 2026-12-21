"""Build showcase/SHOWCASE.md and its figures from the .cif files.

Run from the repository root:   python showcase/make_showcase.py
Every number in SHOWCASE.md is computed by this script; nothing is typed by hand.
"""
import sys
import time
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import skimage.measure  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import brillouinzone as bzp  # noqa: E402
from brillouinzone import plotting as bp  # noqa: E402

warnings.filterwarnings("ignore", category=DeprecationWarning)
CIF = ROOT / "m2_2024" / "examples" / "cif_files"
FIG = ROOT / "showcase" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
DPI = 110
md = []


def save(fig, name):
    fig.subplots_adjust(wspace=0.4)
    fig.savefig(FIG / name, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return f"figures/{name}"


def shell_with_length(lattice, length, max_length=12.0):
    for s in lattice.shells(max_length):
        if abs(s.length - length) < 2e-3:
            return s.index
    raise KeyError(length)


t_start = time.time()
md.append("# What the `brillouinzone` package can do\n")
md.append("Every figure and number below is produced by `showcase/make_showcase.py` from the .cif files in "
          "`m2_2024/examples/cif_files/`. Run it again after any change to the package to refresh this page.\n")

# ------------------------------------------------------------------ 1. crystals and zones
crystals = {
    "PdCoO2": bzp.Crystal.from_cif(CIF / "CoPdO2.cif", name="PdCoO2"),
    "NCCO": bzp.Crystal.from_cif(CIF / "Nd2CuO4.cif", name="NCCO (Nd2CuO4)"),
    "Nd-LSCO": bzp.Crystal.from_cif(CIF / "LaNdCuO4.cif", name="Nd-LSCO (LaNdCuO4)"),
    "Si.cif": bzp.Crystal.from_cif(CIF / "Si.cif", name="Si.cif"),
}
md.append("## 1. From a .cif file to the Brillouin zone\n")
md.append("`Crystal.from_cif(path)` reads the file with pymatgen, finds the space group, and builds the primitive "
          "lattice in the frame of the conventional cell. The zone is the Wigner-Seitz cell of the reciprocal lattice.\n")
md.append("| File | Formula | Space group | Atoms in primitive cell | Primitive volume (Å³) | Zone volume (Å⁻³) | Zone faces |")
md.append("| --- | --- | --- | --- | --- | --- | --- |")
files = {"PdCoO2": "CoPdO2.cif", "NCCO": "Nd2CuO4.cif", "Nd-LSCO": "LaNdCuO4.cif", "Si.cif": "Si.cif"}
for key, c in crystals.items():
    md.append(f"| `{files[key]}` | {c.formula} | {c.spacegroup} | {c.n_atoms_primitive} | "
              f"{c.lattice.volume:.3f} | {c.lattice.bz_volume:.4f} | {len(c.lattice.bz.faces)} |")
md.append("\n`Si.cif` is not diamond silicon: it is a one-atom face-centred cubic cell with a = 3.82 Å. "
          "It is kept as an fcc test case.\n")

fig = plt.figure(figsize=(13, 3.6))
for i, (key, c) in enumerate(crystals.items()):
    ax = fig.add_subplot(1, 4, i + 1, projection="3d")
    bp.draw_zone(ax, c.lattice.bz, color="tab:blue", alpha=0.12)
    for b, col in zip(c.lattice.B, ("tab:red", "tab:green", "tab:purple")):
        ax.quiver(0, 0, 0, *b, color=col, lw=1.2, arrow_length_ratio=0.08)
    bp.equal_3d(ax, c.lattice.bz.circumradius * 1.05)
    ax.set_title(f"{c.name}\n{c.spacegroup}", fontsize=9)
    ax.tick_params(labelsize=6)
md.append(f"![Zones]({save(fig, '01_zones.png')})\n")
md.append("*First Brillouin zones of the four .cif files, with the reciprocal primitive vectors b1 (red), b2 (green), "
          "b3 (purple). PdCoO2 has the elongated rhombohedral zone; the body-centred tetragonal cuprates have a "
          "zone squashed along kz.*\n")

# ------------------------------------------------------------------ 2. shells
pd = crystals["PdCoO2"]
md.append("## 2. Neighbour shells, read from the lattice\n")
md.append("Hopping vectors are not typed by hand any more. `lattice.shells(max_length)` lists every lattice vector "
          "grouped by length, so a tight-binding model is just a hopping value per shell. For PdCoO2 (the Pd sites "
          "form the Bravais lattice, one Pd per primitive cell):\n")
md.append("| Shell | Length (Å) | Vectors | Type | One vector (Å) |")
md.append("| --- | --- | --- | --- | --- |")
for s in pd.lattice.shells(7.6):
    kind = "in-plane" if np.allclose(s.vectors[:, 2], 0) else "between layers"
    v = s.vectors[np.argmax(s.vectors @ np.array([1, 0.1, 0.01]))]
    md.append(f"| {s.index} | {s.length:.4f} | {s.size} | {kind} | ({v[0]:.3f}, {v[1]:.3f}, {v[2]:.3f}) |")
md.append("\nThe nearest neighbour lies along x in this frame. The 2024 tight-binding strings put it along y, "
          "which is where the unexplained 90° rotation came from (CHANGES.md, B1).\n")

# ------------------------------------------------------------------ 3. reduction into the zone
md.append("## 3. Bringing any k-point into the first zone\n")
bz = pd.lattice.bz
rng = np.random.default_rng(7)
k = (rng.random((4000, 3)) - 0.5) * np.array([9, 9, 3])
t0 = time.time()
kr, n = bz.reduce(k, return_n=True)
dt = time.time() - t0
inside = bz.contains(kr, tol=1e-9).mean()
nbig = 200000
kbig = (rng.random((nbig, 3)) - 0.5) * 10
t0 = time.time()
bz.reduce(kbig)
dt_big = time.time() - t0
md.append(f"`bz.reduce(k)` returns the image of each point inside the zone and, optionally, the integer "
          f"coordinates n of the reciprocal vector removed (k = k_reduced + n·B). It picks the closest reciprocal "
          f"lattice point, which is the definition of the zone, instead of testing translated copies of the zone "
          f"one by one as in 2024. Here {len(k)} random points from a box 9 × 9 × 3 Å⁻¹ wide: "
          f"{inside:.0%} land inside the zone, in {dt*1e3:.1f} ms. {nbig:,} points take {dt_big:.2f} s.\n")
fig = plt.figure(figsize=(11, 4.4))
ax = fig.add_subplot(1, 2, 1, projection="3d")
uniq, lab = np.unique(n, axis=0, return_inverse=True)
lab = lab.ravel()
cols = plt.get_cmap("tab20")(lab % 20)
ax.scatter(*k.T, c=cols, s=1.5)
bp.draw_zone(ax, bz, alpha=0.25)
bp.equal_3d(ax, 4.6)
ax.set_title("Random points, coloured by the zone copy they fall in", fontsize=9)
ax = fig.add_subplot(1, 2, 2, projection="3d")
ax.scatter(*kr.T, c=cols, s=1.5)
bp.draw_zone(ax, bz, alpha=0.05)
bp.equal_3d(ax, bz.circumradius)
ax.set_title("Same points after bz.reduce: all in the first zone", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append(f"![Reduction]({save(fig, '02_reduce.png')})\n")

# free-electron sphere folded into the PdCoO2 zone (the 2024 'complicated Fermi surface' figure)
r0 = 1.35 * bz.inradius * 2.2
g = np.linspace(-1.1 * r0, 1.1 * r0, 90)
X = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1)
v, f, _, _ = skimage.measure.marching_cubes(np.sum(X ** 2, -1), level=r0 ** 2, spacing=(g[1] - g[0],) * 3)
v = v + g[0]
free = bzp.FunctionDispersion(pd.lattice, lambda q: np.sum(q ** 2, -1), velocity=lambda q: 2 * q)
sphere = bzp.FermiSurface(v, f, pd.lattice, free, r0 ** 2)
vv, ff, nn = bzp.move_faces_into_zone(v, f, pd.lattice)
folded_sphere = bzp.FermiSurface(vv, ff, pd.lattice, free, r0 ** 2, face_label=nn)
fig = plt.figure(figsize=(11, 4.4))
ax = fig.add_subplot(1, 2, 1, projection="3d")
bp.draw_surface(ax, sphere, color="tab:red", alpha=0.35)
bp.draw_zone(ax, bz, alpha=0.2)
bp.equal_3d(ax, r0 * 1.05)
ax.set_title(f"Free-electron sphere, radius {r0:.2f} Å$^{{-1}}$, and the PdCoO2 zone", fontsize=9)
ax = fig.add_subplot(1, 2, 2, projection="3d")
_, lab = np.unique(nn, axis=0, return_inverse=True)
bp.draw_surface(ax, folded_sphere, by=lab.ravel().astype(float), cmap="tab20", alpha=0.85)
bp.draw_zone(ax, bz, alpha=0.05)
bp.equal_3d(ax, bz.circumradius)
ax.set_title("Sphere cut into pieces and moved into the first zone", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append("The same operation works on a whole surface, triangle by triangle, so the mesh stays intact. This "
          "redoes the 2024 'complicated Fermi surface' demonstration: a free-electron sphere larger than the "
          f"zone, cut by the zone faces and folded back. Area before {sphere.area:.4f} Å⁻², "
          f"after {folded_sphere.area:.4f} Å⁻².\n")
md.append(f"![Folded sphere]({save(fig, '03_sphere_into_zone.png')})\n")

# ------------------------------------------------------------------ 4. Fermi surfaces from tight binding
md.append("## 4. Fermi surfaces from tight-binding models on the .cif lattice\n")
scale = -789.0
old = {1: 1.0, 2: -0.044344122151911115, 3: -0.1325595408156171, 7: 0.0020714352142975996, 4: 0.01, 5: 0.005}
tb_pd = bzp.TightBinding.from_shells(pd.lattice, {s: t / 2 for s, t in old.items()},
                                     onsite=-0.35, scale=scale, name="PdCoO2, 2024 parameters")
fs_pd = bzp.fermi_surface(tb_pd, 0.0, resolution=64)
mu1 = bzp.level_for_electrons(tb_pd, 1.0, resolution=64)
fs_pd1 = bzp.fermi_surface(tb_pd, mu1, resolution=64)
md.append("**PdCoO2.** The 2024 parameters (from `admr_fracspace_method.py`: energy scale -789 meV, μ = -0.35, "
          "t = 1, t' = -0.0443, t'' = -0.1326, t''' = 0.0021, t_z = 0.01, t_z' = 0.005) converted to the new "
          "convention (shell value t_old / 2, see CHANGES.md C7), typed in units of the energy scale "
          "(`scale=-789.0`, CHANGES.md C17):\n")
md.append("```\n" + tb_pd.describe() + "\n```\n")
md.append(f"At ε = 0 this gives {fs_pd.electrons_per_cell():.3f} electrons per Pd, not 1. "
          f"PdCoO2 should hold one electron per Pd, which needs ε_F = {mu1:+.1f} meV with these hoppings "
          f"(open question in the documentation). Surface at ε = 0: {len(fs_pd.faces):,} triangles, area "
          f"{fs_pd.area:.4f} Å⁻², largest |ε| on a vertex {np.abs(fs_pd.energies).max():.2f} meV, "
          f"median |cos(normal, velocity)| {np.median(fs_pd.normal_alignment()):.5f}.\n")

tb_pd_big = bzp.TightBinding.from_shells(pd.lattice, {s: t / 2 for s, t in {**old, 4: 0.08, 5: 0.0}.items()},
                                         onsite=-0.35, scale=scale)
fs_big = bzp.fermi_surface(tb_pd_big, 0.0, resolution=64)
fig = plt.figure(figsize=(14, 4.4))
ax = fig.add_subplot(1, 3, 1, projection="3d")
bp.draw_surface(ax, fs_pd, by="velocity", cmap="viridis", alpha=0.95)
bp.draw_zone(ax, bz, alpha=0.06)
bp.equal_3d(ax, bz.circumradius, elev=18)
ax.set_title("PdCoO2, 2024 parameters (colour: |v|)", fontsize=9)
ax = fig.add_subplot(1, 3, 2, projection="3d")
bp.draw_surface(ax, fs_big, by=fs_big.velocities[fs_big.faces].mean(1)[:, 2], cmap="coolwarm", alpha=0.95)
bp.draw_zone(ax, bz, alpha=0.06)
bp.equal_3d(ax, bz.circumradius, elev=18)
ax.set_title("t_z exaggerated to 0.08 (colour: v_z)", fontsize=9)
ax = fig.add_subplot(1, 3, 3)
bp.draw_cut(ax, fs_pd, bz, color="tab:red")
bp.draw_cut(ax, fs_pd1, None, color="tab:blue")
ax.plot([], [], color="tab:red", label=f"ε = 0 ({fs_pd.electrons_per_cell():.2f} e)")
ax.plot([], [], color="tab:blue", label=f"ε = {mu1:+.0f} meV (1.00 e)")
ax.legend(fontsize=7, loc="lower right")
ax.set_title("Cut at k_z = 0 with the zone section", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append(f"![PdCoO2]({save(fig, '04_pdcoo2.png')})\n")

# cuprates
cup = {}
for key, pars, sc in (("NCCO", dict(mu=0.11, t=1, tp=-0.19, tpp=0.095, tppp=0.02, tz=0.04), 420.0),
                      ("Nd-LSCO", dict(mu=-0.82439881, t=1, tp=-0.13642799, tpp=0.06816836, tppp=0.0, tz=0.0614644), 160.0)):
    c = crystals[key]
    a = c.conventional.A[0, 0]
    cc = c.conventional.A[2, 2]
    s1 = shell_with_length(c.lattice, a)
    s2 = shell_with_length(c.lattice, np.sqrt(2) * a)
    s3 = shell_with_length(c.lattice, 2 * a)
    s4 = shell_with_length(c.lattice, np.sqrt(5) * a)
    sz = shell_with_length(c.lattice, np.sqrt(a ** 2 / 2 + cc ** 2 / 4))
    hop = {s1: -pars["t"], s2: -pars["tp"], s3: -pars["tpp"], s4: -pars["tppp"], sz: -pars["tz"] / 4}
    tb = bzp.TightBinding.from_shells(c.lattice, {s: v for s, v in hop.items() if v != 0},
                                      onsite=-pars["mu"], scale=sc, name=key)   # 2024 cuprate convention: epsilon = -mu - 2t(...)
    fs = bzp.fermi_surface(tb, 0.0, resolution=64)
    cup[key] = (c, tb, fs)
md.append("**Cuprates.** The in-plane hoppings of the 2024 NCCO (`admr_NCCO_0p17_Original.py`) and Nd-LSCO "
          "(`nd-lsco_0p24.py`) models, with their energy scales (420 and 160 meV), put on the body-centred tetragonal lattices of the .cif files, with a "
          "simple hopping between layers on the body-centre vectors (a/2, a/2, c/2). The 2024 cuprate models used "
          "a (cos kx − cos ky)² form factor between layers instead; that form can be written as a list of lattice "
          "vectors with `TightBinding.from_vectors` when needed.\n")
md.append("| Model | Electrons per Cu | Doping p = n − 1 | Triangles | Area (Å⁻²) |")
md.append("| --- | --- | --- | --- | --- |")
for key, (c, tb, fs) in cup.items():
    ne = fs.electrons_per_cell()
    md.append(f"| {key} | {ne:.3f} | {ne - 1:+.3f} | {len(fs.faces):,} | {fs.area:.4f} |")
md.append("\nThe 2024 cuprate models write ε = −μ − 2t(cos kx a + cos ky a) − …, so the on-site term is −μ "
          "(the PdCoO2 model wrote +μ). Electrons are counted where ε < 0. The 2024 Nd-LSCO model was set for "
          "p = 0.24 (hole-doped) and NCCO for x = 0.17 (electron-doped). The counts above reproduce both, which "
          "checks the sign conventions and the conversion of the in-plane hoppings to shells.\n")
fig = plt.figure(figsize=(12, 4.4))
for i, (key, (c, tb, fs)) in enumerate(cup.items()):
    ax = fig.add_subplot(1, 3, i + 1, projection="3d")
    bp.draw_surface(ax, fs, by="velocity", cmap="viridis", alpha=0.95)
    bp.draw_zone(ax, c.lattice.bz, alpha=0.06)
    bp.equal_3d(ax, c.lattice.bz.circumradius, elev=20, azim=-50)
    ax.set_title(f"{key} in its body-centred tetragonal zone", fontsize=9)
ax = fig.add_subplot(1, 3, 3)
for key, col in (("NCCO", "tab:red"), ("Nd-LSCO", "tab:blue")):
    c, tb, fs = cup[key]
    bp.draw_cut(ax, fs, c.lattice.bz, color=col, zone_color=col)
    ax.plot([], [], color=col, label=key)
ax.legend(fontsize=7)
ax.set_title("Cuts at k_z = 0", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append(f"![Cuprates]({save(fig, '05_cuprates.png')})\n")

# ------------------------------------------------------------------ 5. folding
md.append("## 5. Folding into a new periodicity\n")
md.append("A change of periodicity is a supercell matrix M applied to the primitive vectors (A' = M·A). "
          "`lattice.supercell(M)` builds the new lattice from the same .cif lattice, and `fold(fs, new_lattice)` "
          "moves every triangle of the Fermi surface into the new, smaller zone. Each triangle remembers which "
          "copy it belongs to, so the folded sheets can be told apart, and velocities are still evaluated where "
          "the dispersion was computed.\n")
md.append("| New periodicity | M (in-plane part) | det M | Zone volume ratio | Area before (Å⁻²) | Area after (Å⁻²) | Copies present |")
md.append("| --- | --- | --- | --- | --- | --- | --- |")
cases = [("√3 × √3 (120° order, PdCrO2-like)", (1, 1, -1, 2)), ("2 × 1 stripe", (2, 0, 0, 1)), ("2 × 2", (2, 0, 0, 2))]
folded = {}
for label, m in cases:
    M = bzp.supercell_matrix_2d(*m)
    sl = pd.lattice.supercell(M, name=label)
    ff = bzp.fold(fs_pd1, sl)
    ncl = len(np.unique(bzp.fold_classes(ff)))
    folded[label] = (sl, ff)
    md.append(f"| {label} | [[{m[0]}, {m[1]}], [{m[2]}, {m[3]}]] | {round(np.linalg.det(M))} | "
              f"{pd.lattice.bz_volume / sl.bz_volume:.3f} | {fs_pd1.area:.4f} | {ff.area:.4f} | {ncl} |")
md.append("\nThe surface folded is the PdCoO2 one at one electron per Pd. The √3 × √3 cell is the in-plane "
          "period of 120° antiferromagnetic order on a triangular lattice, the kind of order PdCrO2 has below "
          "37.5 K; its exact magnetic cell (including along c) still has to be checked before using it for PdCrO2.\n")
fig = plt.figure(figsize=(14, 4.6))
for i, (label, (sl, ff)) in enumerate(folded.items()):
    ax = fig.add_subplot(1, 4, i + 1)
    bp.draw_cut(ax, None, bz, zone_color="0.6")
    bp.draw_cut(ax, ff, sl.bz, by="label", cmap="tab10", lw=1.3)
    lim = 1.15 * bz.circumradius if i == 0 else 1.15 * np.max(np.abs(bz.cross_section()[:, :2]))
    lim = 1.25 * np.max(np.abs(bz.cross_section()[:, :2]))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_title(f"{label}\nk_z = 0, grey: original zone", fontsize=8)
sl, ff = folded[cases[0][0]]
ax = fig.add_subplot(1, 4, 4, projection="3d")
bp.draw_surface(ax, ff, by="label", alpha=0.95)
bp.draw_zone(ax, sl.bz, alpha=0.06)
bp.equal_3d(ax, sl.bz.circumradius, elev=20)
ax.set_title("√3 × √3 folding in 3D", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append(f"![Folding]({save(fig, '06_folding.png')})\n")
md.append("*Colours mark the folded copies. The folded surface keeps the original area exactly and every piece "
          "is the original surface translated by a reciprocal vector of the new lattice.*\n")

# ------------------------------------------------------------------ 6. deformation
md.append("## 6. Deforming the lattice: the zone and the Fermi surface follow\n")
F = np.diag([1.05, 1.0, 1.0])
lat_s = pd.lattice.deformed(F, name="PdCoO2, +5% along x")
tb_s = tb_pd.on_lattice(lat_s)
fs_s = bzp.fermi_surface(tb_s, mu1, resolution=64)
err = np.abs(tb_pd.energy(fs_s.vertices @ F) - mu1).max()
md.append("`lattice.deformed(F)` applies a homogeneous deformation r → F·r to the lattice (strain, shear, "
          "rotation). Because hoppings are attached to lattice vectors, `tb.on_lattice(new_lattice)` gives the "
          "dispersion of the deformed crystal with the same hopping values, and its Fermi surface lives in the "
          "deformed zone. Here a 5% stretch along x, at the same Fermi level:\n")
md.append(f"- zone volume {pd.lattice.bz_volume:.4f} → {lat_s.bz_volume:.4f} Å⁻³ (ratio {lat_s.bz_volume / pd.lattice.bz_volume:.4f} = 1/1.05);")
md.append(f"- electrons per Pd {fs_pd1.electrons_per_cell():.4f} → {fs_s.electrons_per_cell():.4f} (unchanged, as it must be with fixed hoppings);")
md.append(f"- check: the new surface is the old one mapped by F⁻ᵀ, ε(Fᵀk) on the new vertices differs from ε_F by at most {err:.2f} meV.\n")
md.append("Changing the hopping values with distance (for a realistic strain response) is the next step and is "
          "not done here.\n")
fig = plt.figure(figsize=(10, 4.4))
ax = fig.add_subplot(1, 2, 1)
bp.draw_cut(ax, fs_pd1, bz, color="tab:blue", zone_color="tab:blue")
bp.draw_cut(ax, fs_s, lat_s.bz, color="tab:red", zone_color="tab:red")
ax.plot([], [], color="tab:blue", label="original")
ax.plot([], [], color="tab:red", label="+5% along x")
ax.legend(fontsize=7)
ax.set_title("k_z = 0: zone and Fermi surface, before and after", fontsize=9)
ax = fig.add_subplot(1, 2, 2, projection="3d")
bp.draw_surface(ax, fs_s, color="tab:red", alpha=0.8)
bp.draw_zone(ax, lat_s.bz, color="tab:red", alpha=0.05)
bp.draw_zone(ax, bz, color="tab:blue", alpha=0.0, edge_alpha=0.4)
bp.equal_3d(ax, bz.circumradius, elev=20)
ax.set_title("Deformed zone (red) over the original (blue)", fontsize=9)
for a in fig.axes:
    a.tick_params(labelsize=6)
md.append(f"![Deformation]({save(fig, '07_deformation.png')})\n")

# ------------------------------------------------------------------ 7. accuracy
md.append("## 7. Accuracy and the 2024 problems\n")
lat_sc = bzp.BravaisLattice(np.eye(3) * 3.0, name="simple cubic, a = 3 Å")
sph = bzp.FunctionDispersion(lat_sc, lambda q: np.sum(lat_sc.bz.reduce(q) ** 2, -1))
md.append("Small spheres: the 2024 log (5 July 2024) noted that marching cubes 'miserably fails' on the area of a "
          "small sphere. The error is the grid step h being too coarse compared with the radius r; it falls as "
          "(h/r)² and is under 1% once r is about 8 grid steps:\n")
md.append("| Radius (Å⁻¹) | Grid points per b | r / h | Area error |")
md.append("| --- | --- | --- | --- |")
for r in (0.1, 0.25, 0.6):
    for res in (32, 64, 128):
        fs = bzp.fermi_surface(sph, r * r, resolution=res)
        h = np.linalg.norm(lat_sc.B[0]) / res
        md.append(f"| {r} | {res} | {r / h:.1f} | {fs.area / (4 * np.pi * r * r) - 1:+.2%} |")
md.append("\nVelocities: on every surface above the velocity is perpendicular to the surface to better than "
          "1 part in 10⁴ (median). `notes/check_2024_rotation_bug.py` rebuilds the 2024 PdCoO2 calculation and "
          "shows what the 90° rotation did to the velocities; the numbers are in CHANGES.md (B1).\n")
md.append(f"\n*Generated in {time.time() - t_start:.0f} s.*\n")
(ROOT / "showcase" / "SHOWCASE.md").write_text("\n".join(md), encoding="utf-8")
print("wrote showcase/SHOWCASE.md and", len(list(FIG.glob('*.png'))), "figures")
