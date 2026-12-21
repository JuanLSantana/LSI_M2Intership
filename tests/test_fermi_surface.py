import numpy as np
import pytest

import brillouinzone as bzp


def test_tight_binding_periodic_and_gradient(pdcoo2_tb, rng):
    lat = pdcoo2_tb.lattice
    k = (rng.random((200, 3)) - 0.5) * 4
    G = rng.integers(-3, 4, (200, 3)) @ lat.B
    assert np.allclose(pdcoo2_tb.energy(k + G), pdcoo2_tb.energy(k), atol=1e-8)
    h = 1e-6
    fd = np.stack([(pdcoo2_tb.energy(k + h * e) - pdcoo2_tb.energy(k - h * e)) / (2 * h) for e in np.eye(3)], axis=1)
    assert np.allclose(fd, pdcoo2_tb.velocity(k), rtol=1e-5, atol=1e-4)


def test_from_vectors_symmetrizes(pdcoo2):
    tb = bzp.TightBinding.from_vectors(pdcoo2.lattice, [((1, 0, 0), -1.0)])
    assert len(tb.t) == 2
    k = np.array([[0.3, 0.1, 0.2]])
    assert np.allclose(tb.energy(k), tb.energy(-k))


def test_energy_scale(pdcoo2, pdcoo2_tb, rng):
    """Values typed in units of scale give the same model as absolute values (CHANGES.md C17)."""
    lat = pdcoo2.lattice
    rel = bzp.TightBinding.from_shells(lat, {1: -1.0, 2: 0.19}, onsite=0.3, scale=420.0)
    ab = bzp.TightBinding.from_shells(lat, {1: -420.0, 2: 0.19 * 420.0}, onsite=0.3 * 420.0)
    k = (rng.random((100, 3)) - 0.5) * 4
    assert np.allclose(rel.energy(k), ab.energy(k))
    assert np.allclose(rel.velocity(k), ab.velocity(k))
    assert rel.scale == 420.0 and ab.scale == 1.0
    # with_onsite takes units of scale, on_lattice keeps the scale and the absolute values
    assert np.isclose(rel.with_onsite(0.5).onsite, 210.0)
    same = pdcoo2_tb.on_lattice(lat)
    assert same.scale == pdcoo2_tb.scale and np.array_equal(same.t, pdcoo2_tb.t)
    assert same.onsite == pdcoo2_tb.onsite


@pytest.fixture(scope="module")
def fs(pdcoo2_tb):
    return bzp.fermi_surface(pdcoo2_tb, 0.0, resolution=48)


def test_surface_inside_zone(fs):
    assert np.all(fs.lattice.bz.contains(fs.centroids, tol=1e-9))


def test_vertices_on_the_surface(fs, pdcoo2_tb):
    lo, hi = pdcoo2_tb.band_range()
    assert np.max(np.abs(fs.energies)) < 2e-3 * (hi - lo)


def test_velocity_normal_to_surface(fs):
    """Fails for the 2024 code (CHANGES.md B1)."""
    al = fs.normal_alignment()
    assert np.median(al) > 0.9999 and al.min() > 0.99


def test_area_converges(pdcoo2_tb, fs):
    fine = bzp.fermi_surface(pdcoo2_tb, 0.0, resolution=80)
    assert abs(fine.area / fs.area - 1) < 2e-3


def test_area_same_in_cell_or_zone(pdcoo2_tb, fs):
    raw = bzp.fermi_surface(pdcoo2_tb, 0.0, resolution=48, in_bz=False)
    assert np.isclose(raw.area, fs.area)
    assert np.isclose(raw.vertex_weights.sum(), raw.area)


def test_small_sphere_area():
    """A sphere inside the zone must have area 4 pi r^2 (the 2024 code failed this, log of 5 Jul 2024).

    epsilon(k) = |k reduced into the zone|^2 is periodic and its level set r^2 is an exact sphere
    when r is smaller than the zone's inradius.
    """
    lat = bzp.BravaisLattice(np.eye(3) * 3.0, name="sc")
    disp = bzp.FunctionDispersion(lat, lambda k: np.sum(lat.bz.reduce(k) ** 2, axis=-1))
    for r, res, tol in ((0.25, 64, 0.01), (0.6, 64, 0.005)):
        fs = bzp.fermi_surface(disp, r ** 2, resolution=res)
        assert abs(fs.area / (4 * np.pi * r ** 2) - 1) < tol


def test_level_for_electrons(pdcoo2_tb):
    mu1 = bzp.level_for_electrons(pdcoo2_tb, 1.0, resolution=48)
    fs = bzp.fermi_surface(pdcoo2_tb, mu1, resolution=48)
    assert abs(fs.electrons_per_cell() - 1.0) < 2e-3


def test_level_outside_band(pdcoo2_tb):
    with pytest.raises(ValueError):
        bzp.fermi_surface(pdcoo2_tb, 1e6)


def test_slice_kz0_closed(fs):
    seg = fs.slice((0, 0, 1), 0.0)
    assert len(seg) > 20 and np.allclose(seg[:, :, 2], 0)
