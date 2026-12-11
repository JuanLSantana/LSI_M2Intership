import numpy as np
import pytest

import brillouinzone as bzp


@pytest.fixture(scope="module")
def fs(pdcoo2_tb):
    return bzp.fermi_surface(pdcoo2_tb, 0.0, resolution=48)


@pytest.mark.parametrize("M, N", [((1, 1, -1, 2), 3), ((2, 0, 0, 1), 2), ((2, 0, 0, 2), 4)])
def test_fold_conserves_area_and_states(fs, M, N):
    sl = fs.lattice.supercell(bzp.supercell_matrix_2d(*M))
    ff = bzp.fold(fs, sl)
    assert np.isclose(ff.area, fs.area)
    assert np.all(sl.bz.contains(ff.centroids, tol=1e-9))
    # at most N distinct copies (fewer if the surface misses part of the original zone)
    assert 1 < len(np.unique(bzp.fold_classes(ff))) <= N
    # every folded triangle is the original surface moved by a vector of the new reciprocal lattice
    lo, hi = fs.dispersion.band_range()
    assert np.max(np.abs(ff.energies)) < 2e-3 * (hi - lo)
    assert np.median(ff.normal_alignment()) > 0.9999


def test_fold_rejects_non_sublattice(fs):
    other = fs.lattice.deformed(np.diag([1.1, 1, 1]))
    with pytest.raises(ValueError):
        bzp.fold(fs, other)


def test_fold_twice_equals_fold_once(fs):
    lat = fs.lattice
    s2 = lat.supercell(bzp.supercell_matrix_2d(2, 0, 0, 1))
    s4 = lat.supercell(bzp.supercell_matrix_2d(2, 0, 0, 2))
    twice = bzp.fold(bzp.fold(fs, s2), s4)
    once = bzp.fold(fs, s4)
    assert np.isclose(twice.area, once.area)
    assert np.allclose(np.sort(np.round(twice.centroids, 6), axis=0), np.sort(np.round(once.centroids, 6), axis=0))
    # same folded copies, counted with respect to the original lattice (CHANGES.md F1);
    # triangles keep their order through folding, so the two partitions can be compared directly
    c_once, c_twice = bzp.fold_classes(once), bzp.fold_classes(twice)
    assert len(np.unique(c_once)) == len(np.unique(c_twice))
    assert len(set(zip(c_once, c_twice))) == len(np.unique(c_once))


def test_deformation_moves_surface_consistently(pdcoo2_tb):
    """epsilon'(k) = epsilon(F^T k): the strained surface is the original one mapped by inv(F)^T."""
    F = np.array([[1.03, 0.01, 0], [0, 0.99, 0], [0, 0, 1.02]])
    lat2 = pdcoo2_tb.lattice.deformed(F)
    tb2 = pdcoo2_tb.on_lattice(lat2)
    fs2 = bzp.fermi_surface(tb2, 0.0, resolution=48)
    lo, hi = pdcoo2_tb.band_range()
    assert np.max(np.abs(pdcoo2_tb.energy(fs2.vertices @ F))) < 2e-3 * (hi - lo)
    assert np.all(lat2.bz.contains(fs2.centroids, tol=1e-9))
    # electron count is unchanged by a deformation at fixed level
    fs1 = bzp.fermi_surface(pdcoo2_tb, 0.0, resolution=48)
    assert abs(fs2.electrons_per_cell() - fs1.electrons_per_cell()) < 1e-12
