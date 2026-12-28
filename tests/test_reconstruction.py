"""Tests of the reconstruction with gaps (brillouinzone/reconstruction.py, CHANGES.md R12).

Numbered as in the design page "Design: Fermi surface reconstruction with gaps", section 4 (T1 to T8).
"""
import fractions
import itertools

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import brillouinzone as bzp  # noqa: E402
from brillouinzone import plotting as bp  # noqa: E402

THIRD = fractions.Fraction(1, 3)
CELLS = {
    "sqrt3": bzp.supercell_matrix_2d(1, 1, -1, 2),
    "2x1": bzp.supercell_matrix_2d(2, 0, 0, 1),
    "2x2": bzp.supercell_matrix_2d(2, 0, 0, 2),
    "2x1x2": np.array([[2, 0, 0], [0, 1, 0], [0, 0, 2]]),
}


@pytest.fixture(scope="module")
def sqrt3(pdcoo2):
    """The 120 degree order of Takatsu et al. (q = (1/3, 1/3, 0), hexagonal setting)."""
    return bzp.superlattice_from_ordering(pdcoo2.lattice, [(THIRD, THIRD, 0)], basis=pdcoo2.conventional)


@pytest.fixture(scope="module")
def gapped(pdcoo2_tb, sqrt3):
    return bzp.Reconstruction(pdcoo2_tb, sqrt3, bzp.IsotropicGap(20.0))


# ------------------------------------------------------------------ T1, T2: the new period and the Q_j
@pytest.mark.parametrize("name", list(CELLS))
def test_T1_ordering_vectors_complete_and_closed(pdcoo2, name):
    lat = pdcoo2.lattice
    sl = lat.supercell(CELLS[name])
    Q = bzp.ordering_vectors(lat, sl)
    N = round(sl.volume / lat.volume)
    assert Q.N == N and len(Q.numerators) == N
    assert not np.any(Q.numerators[0])
    # every Q_j is a reciprocal vector of the new lattice: Q . R = 2 pi x integer
    phase = Q.cartesian @ sl.A.T / (2 * np.pi)
    assert np.allclose(phase, np.rint(phase), atol=1e-9)
    # all distinct modulo the original reciprocal lattice, and closed under addition
    for i, j in itertools.combinations(range(N), 2):
        assert not Q.equivalent(Q.numerators[i], Q.numerators[j])
    for i, j in itertools.product(range(N), repeat=2):
        Q.index_of(Q.numerators[i] + Q.numerators[j])      # raises KeyError if not in the set


def test_T2_superlattice_from_ordering(pdcoo2, sqrt3):
    lat = pdcoo2.lattice
    assert sqrt3.is_sublattice_of(lat)
    assert round(sqrt3.volume / lat.volume) == 3
    Q = bzp.ordering_vectors(lat, sqrt3)
    # the ordering vector is in plane, of length |K| = 4 pi / (3 a)
    a = np.linalg.norm(lat.A[0])
    assert np.allclose(Q.cartesian[:, 2], 0, atol=1e-12)
    assert np.allclose(np.linalg.norm(Q.cartesian[1:], axis=1), 4 * np.pi / (3 * a))
    # q = (1/2, 0, 0) of the primitive basis doubles the first vector only
    s2 = bzp.superlattice_from_ordering(lat, [(fractions.Fraction(1, 2), 0, 0)])
    assert round(s2.volume / lat.volume) == 2
    # the basis is reduced: no vector longer than needed (C19)
    assert np.max(np.linalg.norm(sqrt3.A, axis=1)) < 1.01 * max(np.sqrt(3) * a, np.linalg.norm(lat.A[2]))


# ------------------------------------------------------------------ T3, T4: the two conditions on H
def test_T3_hamiltonian_is_hermitian(gapped, rng):
    k = gapped.lattice.bz.random_points(200, rng=rng)
    H = gapped.hamiltonian(k)
    assert H.shape == (200, 3, 3)
    assert np.max(np.abs(H - np.conj(np.swapaxes(H, -1, -2)))) < 1e-12


def test_T4_bands_repeat_in_every_new_zone(gapped, rng):
    k = gapped.lattice.bz.random_points(200, rng=rng)
    E = gapped.bands(k)
    for G in gapped.lattice.B:
        assert np.allclose(gapped.bands(k + G), E, atol=1e-9)
    # but not with half a new reciprocal vector (the test would be empty otherwise)
    assert not np.allclose(gapped.bands(k + 0.5 * gapped.lattice.B[0]), E, atol=1e-6)


# ------------------------------------------------------------------ T5: zero coupling = today's fold
def test_T5_zero_gap_is_the_folded_band(pdcoo2_tb, sqrt3, rng):
    r0 = bzp.Reconstruction(pdcoo2_tb, sqrt3, bzp.IsotropicGap(0.0))
    k = sqrt3.bz.random_points(300, rng=rng)
    expected = np.sort(pdcoo2_tb.energy(k[:, None, :] + r0.Q.cartesian), axis=1)
    assert np.allclose(r0.bands(k), expected, atol=1e-9)
    mu = bzp.level_for_electrons(pdcoo2_tb, 1.0, resolution=48)
    folded = bzp.fold(bzp.fermi_surface(pdcoo2_tb, mu, resolution=48), sqrt3)
    total = sum(fs.area for fs in r0.fermi_surfaces(mu, resolution=48))
    # marching cubes cuts the corners where two folded copies cross (sharp edges), so the
    # reconstructed area is slightly smaller and converges with the grid
    assert 0.96 * folded.area < total <= 1.001 * folded.area


# ------------------------------------------------------------------ T6: the gap
def test_T6_gap_is_twice_delta_at_a_crossing(pdcoo2_tb, pdcoo2):
    delta = 15.0
    sl = pdcoo2.lattice.supercell(CELLS["2x1"])
    r = bzp.Reconstruction(pdcoo2_tb, sl, bzp.IsotropicGap(delta))
    Q2 = r.Q.cartesian[1]
    # at k = -Q2/2 the two copies eps(k) and eps(k + Q2) = eps(Q2/2) are equal, because
    # eps is even (hoppings come in +-R pairs): the 2 x 2 textbook case, split by exactly 2 delta
    assert np.isclose(pdcoo2_tb.energy(-0.5 * Q2), pdcoo2_tb.energy(0.5 * Q2))
    k = -0.5 * Q2
    E = r.bands(k)
    assert np.isclose(E[1] - E[0], 2 * delta, atol=1e-9)


# ------------------------------------------------------------------ T7: electron count
def test_T7_electron_count(pdcoo2_tb, gapped):
    mu = gapped.level_for_electrons(1.0, resolution=48)
    assert abs(gapped.electrons_per_original_cell(mu, resolution=48) - 1.0) < 1e-4
    # the Fermi level moves by less than the gap
    mu0 = bzp.level_for_electrons(pdcoo2_tb, 1.0, resolution=48)
    assert abs(mu - mu0) < 2 * gapped.coupling.delta
    # the same count from the surfaces' own fillings: 2 x sum over bands of (filled fraction) / N
    fss = gapped.fermi_surfaces(mu, resolution=48)
    E = gapped.on_grid(48)
    full = sum(np.all(E[..., b] < mu) for b in range(gapped.n_bands))
    count = (2 * (sum(fs.filling for fs in fss) + full)) / gapped.N
    assert abs(count - 1.0) < 1e-4


# ------------------------------------------------------------------ T8: velocities
def test_T8_velocities_normal_to_the_reconstructed_surfaces(gapped):
    mu = gapped.level_for_electrons(1.0, resolution=48)
    fss = gapped.fermi_surfaces(mu, resolution=48)
    assert len(fss) >= 2
    for fs in fss:
        assert np.median(fs.normal_alignment()) > 0.9999
        assert np.max(np.abs(fs.energies - mu)) < 2.0 * gapped.coupling.delta
        assert np.all(gapped.lattice.bz.contains(fs.centroids, tol=1e-9))
    # Hellmann-Feynman velocity = finite-difference slope of the band
    band = fss[0].dispersion
    k = fss[0].vertices[:50]
    h = 1e-6
    fd = np.stack([(band.energy(k + h * e) - band.energy(k - h * e)) / (2 * h) for e in np.eye(3)], axis=-1)
    assert np.allclose(band.velocity(k), fd, rtol=1e-5, atol=1e-3)


def test_weights_sum_to_one(gapped, rng):
    k = gapped.lattice.bz.random_points(100, rng=rng)
    w = gapped.band(1).weights(k)
    assert np.allclose(w.sum(axis=-1), 1.0)


def test_isotropic_gap_with_q_couples_only_those_pairs(pdcoo2, pdcoo2_tb):
    sl = pdcoo2.lattice.supercell(CELLS["2x2"])
    Q = bzp.ordering_vectors(pdcoo2.lattice, sl)
    q = Q.fractional[1]
    gap = bzp.IsotropicGap(10.0, q=[tuple(fractions.Fraction(x).limit_denominator(4) for x in q)])
    mask = gap.pair_mask(Q)
    assert mask.sum() == 4                     # Q_j pairs that differ by +-q: 2 pairs, both orders
    assert np.all(mask == mask.T)


# ------------------------------------------------------------------ band plot, with and without folding
def test_draw_bands_with_and_without_folding(pdcoo2, pdcoo2_tb, sqrt3, gapped):
    pts = np.array([(0, 0, 0), (0.5, 0, 0), (THIRD, THIRD, 0), (0, 0, 0)], dtype=float) @ pdcoo2.conventional.B
    path = bp.k_path(pts, ["Γ", "M", "K", "Γ"])
    fig, ax = plt.subplots()
    E1 = bp.draw_bands(ax, pdcoo2_tb, path)
    E3 = bp.draw_bands(ax, pdcoo2_tb, path, fold_into=sqrt3)
    Eg = bp.draw_bands(ax, gapped, path, level=0.0)
    plt.close(fig)
    assert E1.shape[1] == 1 and E3.shape[1] == 3 and Eg.shape[1] == 3
    # the unfolded band is one of the folded copies everywhere
    assert np.all(np.min(np.abs(E3 - E1), axis=1) < 1e-9)
    # with zero gap the reconstruction draws exactly the folded copies
    r0 = bzp.Reconstruction(pdcoo2_tb, sqrt3, bzp.IsotropicGap(0.0))
    assert np.allclose(r0.bands(path[0]), E3, atol=1e-9)
    # with the gap, the bands never touch along the path
    assert np.min(np.diff(Eg, axis=1)) > 1.0


# ------------------------------------------------------------------ the four-panel view (CHANGES.md C23)
def test_chain_segments_closes_a_circle():
    t = np.linspace(0, 2 * np.pi, 201)
    pts = np.stack([np.cos(t), np.sin(t), 0 * t], axis=1)
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    rng = np.random.default_rng(3)
    shuffled = segs[rng.permutation(len(segs))]
    flip = rng.random(len(segs)) < 0.5
    shuffled[flip] = shuffled[flip][:, ::-1]            # some segments reversed
    lines = bp.chain_segments(shuffled)
    assert len(lines) == 1 and len(lines[0]) == 201
    assert np.allclose(lines[0][0], lines[0][-1])        # closed


def test_zone_top_is_where_the_kz_axis_leaves_the_zone(pdcoo2, sqrt3):
    for lat in (pdcoo2.lattice, sqrt3):
        top = bp.zone_top(lat.bz)
        assert lat.bz.contains(np.array([0, 0, top * (1 - 1e-9)]))
        assert not lat.bz.contains(np.array([0, 0, top * (1 + 1e-6)]))


def test_draw_folded_panels(pdcoo2_tb, gapped):
    mu = gapped.level_for_electrons(1.0, resolution=32)
    fss = gapped.fermi_surfaces(mu, resolution=32)
    original = bzp.fermi_surface(pdcoo2_tb, mu, resolution=32)
    fig, axes = bp.draw_folded_panels(fss, gapped.lattice, original=original)
    titles = [ax.get_title() for ax in axes.ravel()]
    assert titles[0].startswith("k_z = 0.000") and titles[2].startswith("k_y") and titles[3].startswith("k_x")
    top = bp.zone_top(gapped.lattice.bz)
    kz = float(titles[1].split("=")[1].split()[0])
    assert 0.8 * top < kz < top
    # every panel has: two zone outlines, and line collections for the original and each band
    for ax in axes.ravel():
        assert len(ax.lines) >= 2 and len(ax.collections) >= 1
    plt.close(fig)
    # the bottom-row planes can be moved off the axes
    fig, axes = bp.draw_folded_panels(fss, gapped.lattice, ky=0.25, kx=-0.1)
    assert axes[1, 0].get_title().startswith("k_y = 0.250") and axes[1, 1].get_title().startswith("k_x = -0.100")
    plt.close(fig)
