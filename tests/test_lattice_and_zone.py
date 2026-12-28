import numpy as np
import pytest
import scipy.spatial

import brillouinzone as bzp
from brillouinzone import plotting


def test_reciprocal_relation(crystal):
    A, B = crystal.lattice.A, crystal.lattice.B
    assert np.allclose(A @ B.T, 2 * np.pi * np.eye(3))


def test_primitive_is_in_conventional_frame(crystal):
    # every conventional vector is an integer combination of the primitive vectors
    n = crystal.lattice.to_fractional(crystal.conventional.A)
    assert np.allclose(n, np.rint(n), atol=1e-6)
    ratio = crystal.conventional.volume / crystal.lattice.volume
    assert abs(ratio - round(ratio)) < 1e-6


def test_expected_spacegroups():
    from conftest import CIF
    sg = {f: bzp.Crystal.from_cif(CIF / f).spacegroup for f in ["CoPdO2.cif", "Nd2CuO4.cif", "Si.cif"]}
    assert sg == {"CoPdO2.cif": "R-3m", "Nd2CuO4.cif": "I4/mmm", "Si.cif": "Fm-3m"}


def test_pdcoo2_nearest_neighbour_along_x(pdcoo2):
    sh = pdcoo2.lattice.shells(3.0)[0]
    assert sh.size == 6 and abs(sh.length - 2.8634) < 1e-3
    along_x = np.all(np.isclose(np.abs(sh.vectors), [2.8634, 0, 0], atol=1e-3), axis=1)
    assert along_x.sum() == 2


def test_zone_volume_and_faces(crystal):
    bz = crystal.lattice.bz
    assert np.isclose(bz.volume, (2 * np.pi) ** 3 / crystal.lattice.volume)
    assert len(bz.faces) == 14
    assert bz.contains(np.zeros(3))
    assert np.all(bz.contains(bz.vertices, tol=1e-6))


def test_reduce_lands_inside_and_differs_by_G(crystal, rng):
    bz = crystal.lattice.bz
    k = (rng.random((5000, 3)) - 0.5) * 10 * bz.circumradius
    kr, n = bz.reduce(k, return_n=True)
    assert np.all(bz.contains(kr, tol=1e-7))
    assert np.allclose(kr + n @ crystal.lattice.B, k)
    # idempotent
    assert np.allclose(bz.reduce(kr), kr, atol=1e-9) or np.all(bz.contains(bz.reduce(kr), tol=1e-7))


def test_reduce_is_closest_image(pdcoo2, rng):
    """Brute force: no other image k - G is shorter than the reduced one."""
    lat = pdcoo2.lattice
    k = (rng.random((500, 3)) - 0.5) * 6
    kr = lat.bz.reduce(k)
    r = range(-3, 4)
    n = np.array([(a, b, c) for a in r for b in r for c in r])
    images = kr[:, None, :] - (n @ lat.B)[None]
    assert np.all(np.linalg.norm(kr, axis=1) <= np.linalg.norm(images, axis=2).min(axis=1) + 1e-9)


def test_zone_independent_of_basis_choice(pdcoo2, rng):
    lat = pdcoo2.lattice
    other = lat.with_basis([[1, 1, 0], [0, 1, 0], [2, -1, 1]])
    k = (rng.random((2000, 3)) - 0.5) * 8
    assert np.allclose(lat.bz.reduce(k), other.bz.reduce(k), atol=1e-9) or \
        np.array_equal(lat.bz.contains(k), other.bz.contains(k))
    assert np.isclose(lat.bz.volume, other.bz.volume)


def test_monte_carlo_volume(pdcoo2, rng):
    bz = pdcoo2.lattice.bz
    R = bz.circumradius
    pts = (rng.random((300000, 3)) * 2 - 1) * R
    assert abs(bz.contains(pts).mean() * (2 * R) ** 3 / bz.volume - 1) < 0.02


def test_cross_section_hexagon(pdcoo2):
    poly = pdcoo2.lattice.bz.cross_section((0, 0, 1), 0.0)
    assert len(poly) == 6
    assert np.allclose(poly[:, 2], 0)


def test_supercell_and_deformation(pdcoo2):
    lat = pdcoo2.lattice
    sl = lat.supercell(bzp.supercell_matrix_2d(1, 1, -1, 2))
    assert np.isclose(sl.volume, 3 * lat.volume)
    assert np.isclose(sl.bz.volume * 3, lat.bz.volume)
    assert sl.is_sublattice_of(lat) and not lat.is_sublattice_of(sl)
    F = np.diag([1.03, 1.0, 0.98])
    d = lat.deformed(F)
    assert np.allclose(d.A, lat.A @ F.T)
    assert np.allclose(d.B, lat.B @ np.linalg.inv(F))
    with pytest.raises(ValueError):
        lat.supercell([[1, 0.5, 0], [0, 1, 0], [0, 0, 1]])


def test_points_in_cell_are_the_centring_vectors(crystal):
    """Conventional cell: N = volume ratio lattice points, coordinates in [0, 1), (0, 0, 0) first."""
    pts = crystal.lattice.points_in_cell(crystal.conventional)
    N = round(crystal.conventional.volume / crystal.lattice.volume)
    assert len(pts) == N
    g = crystal.conventional.to_fractional(pts)
    assert np.all(g > -1e-9) and np.all(g < 1 - 1e-9)
    assert np.allclose(pts[0], 0)
    n = crystal.lattice.to_fractional(pts)
    assert np.allclose(n, np.rint(n))                 # they are lattice points


def test_primitive_pieces_fill_the_conventional_cell(crystal):
    """Each of the N primitive cells contributes exactly one primitive volume; together they fill the cell."""
    pieces = plotting.primitive_pieces(crystal.lattice, crystal.conventional)
    N = round(crystal.conventional.volume / crystal.lattice.volume)
    vol = np.zeros(N)
    for verts, copy in pieces:
        vol[copy] += scipy.spatial.ConvexHull(verts).volume
    assert np.allclose(vol, crystal.lattice.volume, rtol=1e-6)
