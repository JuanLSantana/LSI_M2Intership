"""Reproduce the 90-degree rotation problem of the 2024 fractional-space code (CHANGES.md B1).

The 2024 code (m2_2024/brillouinzone/Overrides_for_testing.py) did, in effect:
  * energies on the grid:   e_old(R90^T k)        (rotated, so the surface is right)
  * Fermi points:           k_F = f @ B           (not rotated)
  * velocities:             grad e_old (k_F)      (NOT rotated: wrong function)
where e_old is the hand-written PdCoO2 string with a nearest neighbour along y.

This script rebuilds e_old from the 2024 strings, computes the surface the way
2024 did, and measures (1) whether the hopping vectors of e_old are lattice
vectors of the .cif lattice, with and without rotation, and (2) how far the
2024 velocities are from the surface normal. Run from the repository root:

    python notes/check_2024_rotation_bug.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import brillouinzone as bzp  # noqa: E402

s3 = np.sqrt(3)
a, c = 2.8634, 17.8733   # conventional a and c of the .cif (2024 used 2.86 and 17.87)
p = dict(mu=-0.35, t=1.0, tp=-0.044344122151911115, tpp=-0.1325595408156171,
         tppp=0.0020714352142975996, tz=0.01, tzp=0.005)

# hopping vectors exactly as written in the 2024 strings (each +-pair once)
R_old = {
    "t":    [(0, a, 0), (s3*a/2, -a/2, 0), (-s3*a/2, -a/2, 0)],
    "tp":   [(s3*a, 0, 0), (s3*a/2, -3*a/2, 0), (-s3*a/2, -3*a/2, 0)],
    "tpp":  [(0, 2*a, 0), (s3*a, -a, 0), (-s3*a, -a, 0)],
    "tppp": [(s3*a/2, -5*a/2, 0), (s3*a/2, 5*a/2, 0), (s3*a, -2*a, 0), (s3*a, 2*a, 0),
             (3*s3*a/2, -a/2, 0), (3*s3*a/2, a/2, 0)],
    "tz":   [(s3*a/3, 0, c/3), (-s3*a/6, a/2, c/3), (-s3*a/6, -a/2, c/3)],
    "tzp":  [(-2*s3*a/3, 0, c/3), (s3*a/3, -a, c/3), (s3*a/3, a, c/3)],
}


def e_old(k):
    out = p["mu"] * np.ones(k.shape[:-1])
    for name, vecs in R_old.items():
        for r in vecs:
            out = out + p[name] * np.cos(k @ np.array(r))
    return out


def grad_e_old(k):
    out = np.zeros_like(k)
    for name, vecs in R_old.items():
        for r in vecs:
            r = np.array(r)
            out -= p[name] * np.sin(k @ r)[..., None] * r
    return out


R90 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])

crystal = bzp.Crystal.from_cif(Path(__file__).resolve().parents[1] / "m2_2024/examples/cif_files/CoPdO2.cif")
lat = crystal.lattice


def are_lattice_vectors(vectors):
    f = lat.to_fractional(np.array(vectors))
    return np.allclose(f, np.rint(f), atol=1e-3)


allR = [r for vecs in R_old.values() for r in vecs]
print("2024 hopping vectors are lattice vectors of the .cif lattice?")
print("  as written (nearest neighbour along y):", are_lattice_vectors(allR))
print("  after the 90 degree rotation          :", are_lattice_vectors([R90 @ np.array(r) for r in allR]))

# the surface 2024 computed: energies e_old(R90^T k)
rotated = bzp.FunctionDispersion(lat, lambda k: e_old(k @ R90), name="e_old rotated")
fs = bzp.fermi_surface(rotated, 0.0, resolution=48)
n = fs.face_normals
n /= np.linalg.norm(n, axis=1)[:, None]


def alignment(v):
    v = v[fs.faces].mean(axis=1)
    return np.abs(np.einsum("ij,ij->i", n, v)) / np.linalg.norm(v, axis=1)


v_right = rotated.velocity(fs.vertices)          # gradient of the function actually used
v_2024 = grad_e_old(fs.vertices)                 # what 2024 computed
for label, v in (("correct velocities", v_right), ("2024 velocities   ", v_2024)):
    al = alignment(v)
    print(f"{label}: |cos(normal, v)| median {np.median(al):.4f}, min {al.min():.4f}, "
          f"fraction below 0.9: {np.mean(al < 0.9):.2%}")
ang = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", v_right, v_2024) /
                                   (np.linalg.norm(v_right, axis=1) * np.linalg.norm(v_2024, axis=1)), -1, 1)))
print(f"angle between correct and 2024 velocity: median {np.median(ang):.1f} deg, max {ang.max():.1f} deg")
vz_r, vz_o = v_right[:, 2], v_2024[:, 2]
print(f"v_z (drives c-axis transport): rms correct {np.sqrt(np.mean(vz_r**2)):.4g}, "
      f"rms of the 2024 error {np.sqrt(np.mean((vz_o - vz_r)**2)):.4g}, "
      f"correlation {np.corrcoef(vz_r, vz_o)[0, 1]:+.3f}")
vin_r, vin_o = v_right[:, :2], v_2024[:, :2]
print(f"in-plane |v| relative error: median {np.median(np.abs(np.linalg.norm(vin_o,axis=1)/np.linalg.norm(vin_r,axis=1)-1)):.2%}")
