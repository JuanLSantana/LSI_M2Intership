"""Matplotlib helpers to draw cells, zones, Fermi surfaces and their cuts.

Outside libraries are written with their full names (``matplotlib.collections.LineCollection``,
``scipy.spatial.ConvexHull``...), except the usual ``np`` and ``plt`` (CHANGES.md C15).
"""
from __future__ import annotations

import itertools

import matplotlib.collections
import matplotlib.pyplot as plt
import mpl_toolkits.mplot3d.art3d
import numpy as np
import scipy.optimize
import scipy.spatial

from .folding import fold_classes
from .reconstruction import ordering_vectors


def draw_zone(ax, bz, color="k", alpha=0.08, edge_alpha=0.6, lw=0.8, offset=(0, 0, 0)):
    """Draw a Brillouin zone (``BrillouinZone``) on a 3D axis."""
    off = np.asarray(offset, float)
    polys = [f + off for f in bz.faces]
    pc = mpl_toolkits.mplot3d.art3d.Poly3DCollection(polys, facecolor=color, alpha=alpha, edgecolor="none")
    ax.add_collection3d(pc)
    for f in polys:
        loop = np.vstack([f, f[:1]])
        ax.plot(*loop.T, color=color, lw=lw, alpha=edge_alpha)


def draw_surface(ax, fs, color="tab:red", alpha=0.9, by=None, cmap="tab10", lw=0.0):
    """Draw a ``FermiSurface`` on a 3D axis.

    ``by`` can be None (one colour), 'label' (folded copy), 'velocity' (|v|),
    or an array with one value per triangle.
    """
    tri = fs.triangles
    if by is None:
        fc = color
    else:
        if isinstance(by, str) and by == "label":
            vals = fold_classes(fs).astype(float)
            norm = plt.Normalize(0, max(10, vals.max() + 1))
        elif isinstance(by, str) and by == "velocity":
            vals = np.linalg.norm(fs.velocities[fs.faces].mean(axis=1), axis=1)
            norm = plt.Normalize(vals.min(), vals.max())
        else:
            vals = np.asarray(by, float)
            norm = plt.Normalize(vals.min(), vals.max())
        fc = plt.get_cmap(cmap)(norm(vals))
    pc = mpl_toolkits.mplot3d.art3d.Poly3DCollection(tri, facecolors=fc, alpha=alpha, linewidths=lw,
                                                     edgecolor="k" if lw else "none")
    ax.add_collection3d(pc)
    return pc


def equal_3d(ax, radius, elev=22, azim=-60):
    for set_lim in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
        set_lim(-radius, radius)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel(r"$k_x$ (Å$^{-1}$)")
    ax.set_ylabel(r"$k_y$ (Å$^{-1}$)")
    ax.set_zlabel(r"$k_z$ (Å$^{-1}$)")


def draw_cut(ax, fs=None, bz=None, normal=(0, 0, 1), offset=0.0, color="tab:red",
             by=None, cmap="tab10", lw=1.2, zone_color="k"):
    """2D cut by the plane k.normal = offset (default k_z = 0): zone outline and surface lines.

    Only planes perpendicular to z are drawn in (k_x, k_y) coordinates.
    """
    if bz is not None:
        poly = bz.cross_section(normal, offset)
        if len(poly):
            loop = np.vstack([poly, poly[:1]])
            ax.plot(loop[:, 0], loop[:, 1], color=zone_color, lw=1)
    if fs is not None:
        segs = fs.slice(normal, offset)
        if by == "label" and len(segs):
            # colour each segment by the class of the triangle it came from
            cls = _segment_classes(fs, normal, offset, fold_classes(fs))
            cols = plt.get_cmap(cmap)(cls % 10)
            ax.add_collection(matplotlib.collections.LineCollection(segs[:, :, :2], colors=cols, lw=lw))
        else:
            ax.add_collection(matplotlib.collections.LineCollection(segs[:, :, :2], colors=color, lw=lw))
    ax.set_aspect("equal")
    ax.set_xlabel(r"$k_x$ (Å$^{-1}$)")
    ax.set_ylabel(r"$k_y$ (Å$^{-1}$)")


def _segment_classes(fs, normal, offset, face_cls):
    nrm = np.asarray(normal, float)
    nrm = nrm / np.linalg.norm(nrm)
    d = fs.triangles @ nrm - offset
    out = []
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        m = (np.sign(d[:, a]) != np.sign(d[:, b])) & (np.sign(d[:, a]) != np.sign(d[:, c])) & (d[:, a] != 0)
        out.append(face_cls[m])
    return np.concatenate(out)


# ---------------------------------------------------------------- real-space cells
def draw_cell(ax, A, origin=(0, 0, 0), color="k", lw=1.0, alpha=0.0, edge_alpha=1.0):
    """Draw the cell (parallelepiped) spanned by the rows of ``A``, starting at ``origin``, on a 3D axis.

    ``alpha`` is the opacity of the faces (0: edges only).
    """
    A = np.asarray(A, float)
    o = np.asarray(origin, float)
    corner = {c: o + np.array(c) @ A for c in itertools.product((0, 1), repeat=3)}
    for c in corner:                       # 12 edges: join corners that differ in one coordinate
        for i in range(3):
            if c[i] == 0:
                d = list(c)
                d[i] = 1
                ax.plot(*np.array([corner[c], corner[tuple(d)]]).T, color=color, lw=lw, alpha=edge_alpha)
    if alpha > 0:
        faces = []
        for i in range(3):                 # 6 faces: coordinate i fixed at 0 or 1
            j, k = [x for x in range(3) if x != i]
            for side in (0, 1):
                loop = []
                for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    c = [0, 0, 0]
                    c[i], c[j], c[k] = side, a, b
                    loop.append(corner[tuple(c)])
                faces.append(loop)
        ax.add_collection3d(mpl_toolkits.mplot3d.art3d.Poly3DCollection(
            faces, facecolor=color, alpha=alpha, edgecolor="none"))


def primitive_pieces(lattice, cell):
    """Cut one ``cell`` (e.g. the conventional cell) into pieces of primitive cells of ``lattice``.

    The cell holds N = cell.volume / lattice.volume lattice points
    (``lattice.points_in_cell(cell)``), each the origin of one primitive cell.
    Those N primitive cells stick out of the cell, but the parts that stick out
    come back inside when moved by a vector of ``cell``. This function returns
    the pieces: a list of ``(vertices, copy)``, where ``vertices`` are the
    corners of one convex piece and ``copy`` (0..N-1) says which of the N
    primitive cells it belongs to. The pieces of one copy add up to one
    primitive cell volume and all pieces fill the cell exactly.
    """
    origins = lattice.points_in_cell(cell)
    H_cell = _cell_halfspaces(cell.A, np.zeros(3))
    M = np.rint(lattice.to_fractional(cell.A)).astype(int)
    corners = np.array(list(itertools.product((0, 1), repeat=3))) @ M
    lo, hi = corners.min(axis=0) - 1, corners.max(axis=0)
    pieces = []
    for n in itertools.product(*[range(a, b + 1) for a, b in zip(lo, hi)]):
        o = lattice.to_cartesian(n)                             # origin of this primitive cell
        H = np.vstack([H_cell, _cell_halfspaces(lattice.A, o)])
        x0 = _interior_point(H)
        if x0 is None:                                          # this cell does not overlap the big one
            continue
        verts = scipy.spatial.HalfspaceIntersection(H, x0).intersections
        # which of the N primitive cells this one is, up to a vector of `cell`
        g = cell.to_fractional(o - origins)
        copy = int(np.argmin(np.abs(g - np.rint(g)).sum(axis=1)))
        pieces.append((verts, copy))
    return pieces


def draw_primitive_in_conventional(ax, crystal, pieces=False, cmap="tab10", alpha=0.3):
    """Show how the conventional cell is made of primitive cells (3D axis).

    ``pieces=False``: the N primitive cells drawn from the N lattice points of the
    conventional cell, one colour each, with the conventional cell in black.
    ``pieces=True``: the conventional cell cut into the parts of those N
    primitive cells, same colours (see ``primitive_pieces``).
    Returns the N origins.
    """
    prim, conv = crystal.lattice, crystal.conventional
    origins = prim.points_in_cell(conv)
    colours = plt.get_cmap(cmap)(np.arange(len(origins)) % 10)
    if pieces:
        for verts, copy in primitive_pieces(prim, conv):
            hull = scipy.spatial.ConvexHull(verts)
            ax.add_collection3d(mpl_toolkits.mplot3d.art3d.Poly3DCollection(
                verts[hull.simplices], facecolor=colours[copy], alpha=alpha, edgecolor="none"))
    else:
        for o, col in zip(origins, colours):
            draw_cell(ax, prim.A, origin=o, color=col, lw=1.5, alpha=alpha)
    draw_cell(ax, conv.A, color="k", lw=1.5)
    ax.scatter(*origins.T, color=colours, s=40, depthshade=False)
    # axis limits: the conventional cell, plus the primitive cells when they are drawn whole
    every = np.array(list(itertools.product((0, 1), repeat=3))) @ conv.A
    if not pieces:
        every = np.vstack([every] + [o + np.array(list(itertools.product((0, 1), repeat=3))) @ prim.A for o in origins])
    centre = 0.5 * (every.min(axis=0) + every.max(axis=0))
    half = 0.5 * np.max(every.max(axis=0) - every.min(axis=0))
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[1] - half, centre[1] + half)
    ax.set_zlim(centre[2] - half, centre[2] + half)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_zlabel("z (Å)")
    return origins


def _cell_halfspaces(A, origin):
    """The 6 inequalities of the cell origin + [0, 1]^3 @ A, as rows (h, c) meaning h.r + c <= 0."""
    Q = np.linalg.inv(A)                    # coordinates in the cell: f = (r - origin) @ Q
    rows = []
    for i in range(3):
        q = Q[:, i]
        rows.append(np.append(-q, q @ origin))           # f_i >= 0
        rows.append(np.append(q, -q @ origin - 1.0))     # f_i <= 1
    return np.array(rows)


def _interior_point(H, margin=1e-6):
    """A point strictly inside all the inequalities H (rows h, c: h.r + c <= 0), or None."""
    norms = np.linalg.norm(H[:, :3], axis=1)
    res = scipy.optimize.linprog(c=[0, 0, 0, -1], A_ub=np.column_stack([H[:, :3], norms]), b_ub=-H[:, 3],
                                 bounds=[(None, None)] * 3 + [(0, None)])
    if res.status != 0 or res.x[3] < margin:
        return None
    return res.x[:3]


# ---------------------------------------------------------------- band structure (spaghetti) plots
def k_path(points, labels=None, n_per_inverse_angstrom: float = 200.0):
    """Straight segments between k points, for a band-structure plot.

    Parameters
    ----------
    points : (P, 3) Cartesian k points (inverse Angstrom) visited in order, for
        example ``np.array([(0, 0, 0), (1/2, 0, 0), (1/3, 1/3, 0), (0, 0, 0)]) @ crystal.conventional.B``
        for Gamma - M - K - Gamma of a hexagonal crystal.
    labels : one label per point (e.g. ``["Γ", "M", "K", "Γ"]``)
    n_per_inverse_angstrom : sampling density along the path

    Returns ``(k, x, ticks, labels)``: k (S, 3) the sampled points, x (S,) the
    distance travelled along the path (inverse Angstrom), ticks the x of each
    given point. The distance is in inverse Angstrom so that slopes in the plot
    are real velocities.
    """
    P = np.asarray(points, dtype=float)
    labels = list(labels) if labels is not None else [""] * len(P)
    ks, xs, ticks = [], [], [0.0]
    x0 = 0.0
    for a, b in zip(P[:-1], P[1:]):
        L = float(np.linalg.norm(b - a))
        n = max(int(np.ceil(L * n_per_inverse_angstrom)), 2)
        t = np.linspace(0.0, 1.0, n)
        ks.append(a + t[:, None] * (b - a))
        xs.append(x0 + t * L)
        x0 += L
        ticks.append(x0)
    return np.concatenate(ks), np.concatenate(xs), np.array(ticks), labels


def draw_bands(ax, model, path, color="k", lw=1.2, ls="-", label=None, level=None, fold_into=None, **kwargs):
    """Band-structure ("spaghetti") plot of ``model`` along ``path`` (from ``k_path``).

    Works with and without folding:

    * a single band (``TightBinding``, ``FunctionDispersion``): draws epsilon(k);
    * a ``TightBinding`` with ``fold_into=superlattice``: draws the N folded copies
      epsilon(k + Q_j), without gaps (the bands that ``folding.fold`` cuts the
      surface into);
    * a ``reconstruction.Reconstruction``: draws its N bands, gaps included.

    ``level`` draws a horizontal dashed line (e.g. the Fermi level). Returns the
    energies drawn, shape (S, number of bands).
    """
    k, x, ticks, labels = path
    if hasattr(model, "bands"):
        E = model.bands(k)
    elif fold_into is not None:
        Q = ordering_vectors(model.lattice, fold_into)
        E = np.sort(model.energy(k[:, None, :] + Q.cartesian), axis=1)
    else:
        E = model.energy(k)[:, None]
    for b in range(E.shape[1]):
        ax.plot(x, E[:, b], color=color, lw=lw, ls=ls, label=label if b == 0 else None, **kwargs)
    for t in ticks:
        ax.axvline(t, color="0.75", lw=0.6, zorder=0)
    if level is not None:
        ax.axhline(level, color="tab:blue", lw=0.8, ls="--", zorder=0)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.set_xlim(ticks[0], ticks[-1])
    ax.set_ylabel("Energy")
    return E


# ---------------------------------------------------------------- the four-panel view of folded surfaces
_PLANES = {   # plane name: (normal, the two Cartesian axes drawn, their labels)
    "xy": ((0, 0, 1), (0, 1), (r"$k_x$ (Å$^{-1}$)", r"$k_y$ (Å$^{-1}$)")),
    "xz": ((0, 1, 0), (0, 2), (r"$k_x$ (Å$^{-1}$)", r"$k_z$ (Å$^{-1}$)")),
    "yz": ((1, 0, 0), (1, 2), (r"$k_y$ (Å$^{-1}$)", r"$k_z$ (Å$^{-1}$)")),
}
_FIXED = {"xy": "k_z", "xz": "k_y", "yz": "k_x"}


def draw_section(ax, plane="xy", value=0.0, fs=None, bz=None, color="tab:red", lw=1.2, ls="-",
                 zone_color="k", zone_lw=1.0):
    """Cut of a surface and/or a zone by a coordinate plane, drawn in that plane's own axes.

    ``plane`` is "xy" (k_z = value, drawn in k_x, k_y), "xz" (k_y = value, drawn in k_x, k_z)
    or "yz" (k_x = value, drawn in k_y, k_z). Same idea as ``draw_cut``, which only draws
    planes perpendicular to z. Returns nothing; sets the axis labels and equal aspect.
    """
    normal, (i, j), (xl, yl) = _PLANES[plane]
    if bz is not None:
        poly = bz.cross_section(normal, value)
        if len(poly):
            loop = np.vstack([poly, poly[:1]])
            ax.plot(loop[:, i], loop[:, j], color=zone_color, lw=zone_lw)
    if fs is not None:
        segs = fs.slice(normal, value)
        if len(segs):
            # joined into continuous lines, so that dotted and dashed styles look regular
            lines = [ln[:, [i, j]] for ln in chain_segments(segs)]
            ax.add_collection(matplotlib.collections.LineCollection(lines, colors=color, lw=lw, linestyles=ls))
    ax.set_aspect("equal")
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)


def chain_segments(segs, decimals: int = 9) -> list:
    """Join the segments of ``FermiSurface.slice`` (S, 2, 3) into polylines (a list of (P, 3) arrays).

    Two segments are joined where they share an end point (to ``decimals`` decimals; neighbouring
    triangles compute their common point from the same edge). A closed orbit comes back to its
    first point. Lines are broken where the surface was cut into pieces by the zone faces.
    """
    segs = np.asarray(segs, dtype=float)
    keys = [tuple(np.round(p, decimals)) for p in segs.reshape(-1, 3)]
    ends = {}
    for n, key in enumerate(keys):
        ends.setdefault(key, []).append(n)          # n = 2 * segment + (0 or 1)
    used = np.zeros(len(segs), dtype=bool)
    lines = []
    for start in range(len(segs)):
        if used[start]:
            continue
        used[start] = True
        line = [segs[start, 0], segs[start, 1]]
        for direction in (1, 0):                     # grow from the second end, then from the first
            end = 2 * start + direction
            while True:
                nxt = [m for m in ends[keys[end]] if not used[m // 2]]
                if not nxt:
                    break
                m = nxt[0]
                used[m // 2] = True
                other = m ^ 1                        # the other end of that segment
                p = segs[other // 2, other % 2]
                if direction == 1:
                    line.append(p)
                else:
                    line.insert(0, p)
                end = other
        lines.append(np.array(line))
    return lines


def zone_top(bz) -> float:
    """k_z where the k_z axis leaves the zone (the Γ-Z distance): min over G with G_z > 0 of (|G|²/2) / G_z."""
    G = bz.G[bz.G[:, 2] > 1e-12]
    return float(np.min(0.5 * np.einsum("ij,ij->i", G, G) / G[:, 2]))


BAND_COLOURS = ("tab:red", "tab:green", "tab:purple", "tab:orange", "tab:brown", "tab:pink")


def draw_folded_panels(surfaces, lattice, original=None, original_lattice=None, kz_max=None, ky=0.0, kx=0.0,
                       axes=None, colours=BAND_COLOURS, lw=1.6, title=None):
    """The standard view of folded or reconstructed Fermi surfaces: four 2D cuts (JLo, 28 December 2026).

    =========  ================================  =====================
    panel      plane                             drawn in
    =========  ================================  =====================
    [0, 0]     k_z = 0                           k_x, k_y
    [0, 1]     k_z = kz_max (top of the zone)    k_x, k_y
    [1, 0]     k_y = ky (default 0)              k_x, k_z
    [1, 1]     k_x = kx (default 0)              k_y, k_z
    =========  ================================  =====================

    Every panel shows the new zone (black), the original zone (grey), the original,
    unfolded surface (dotted black, lw 0.8) and the folded surfaces, one colour per band.

    Parameters
    ----------
    surfaces : a ``FermiSurface`` or a list of them (``Reconstruction.fermi_surfaces``, or
        ``fold(...)`` for the folding without gaps). A surface with ``band_index`` gets the colour
        ``colours[band_index]``; otherwise colours are used in order.
    lattice : the new lattice (its zone is drawn in black). For a ``Reconstruction`` pass
        ``rec.lattice``.
    original : the unfolded ``FermiSurface`` (e.g. ``fermi_surface(tb, level)``), drawn dotted.
    original_lattice : the original lattice (its zone is drawn in grey); defaults to
        ``original.lattice`` when ``original`` is given.
    kz_max : the k_z of panel [0, 1]. Default: where the k_z axis leaves the new zone
        (``zone_top``), moved down by the height of the tallest triangle (about one grid
        step), so that the plane meets every piece of the surface. The value is in the title.
    ky, kx : where the bottom-row planes cut (Å⁻¹). Move them off 0 to cut through pockets that
        sit away from the axes, e.g. ky = kx = π/(2a) for the (π/2, π/2) pockets of a square lattice.
    axes : a 2 x 2 array of matplotlib axes to draw into; a new figure is made if None.

    Returns (fig, axes).
    """
    if not isinstance(surfaces, (list, tuple)):
        surfaces = [surfaces]
    if original_lattice is None and original is not None:
        original_lattice = original.lattice
    if kz_max is None:
        # just below the top of the zone: triangles cut by a zone face are moved whole to one side
        # or the other (see fermisurface.move_faces_into_zone), so a plane exactly on the face
        # meets only half of them. One triangle height below the face, every piece is met.
        heights = [np.ptp(fs.triangles[:, :, 2], axis=1).max() for fs in surfaces if len(fs.faces)]
        kz_max = zone_top(lattice.bz) - (max(heights) if heights else 1e-6)
    if axes is None:
        fig, axes = plt.subplots(2, 2, figsize=(11, 10))
    else:
        fig = axes[0, 0].figure
    # top row: the two k_x-k_y cuts; bottom row: the two cuts that contain the k_z axis
    panels = [((0, 0), "xy", 0.0), ((0, 1), "xy", kz_max), ((1, 0), "xz", ky), ((1, 1), "yz", kx)]
    for (r, c), plane, value in panels:
        ax = axes[r, c]
        if original_lattice is not None:
            draw_section(ax, plane, value, bz=original_lattice.bz, zone_color="0.65")
        draw_section(ax, plane, value, bz=lattice.bz, zone_color="k")
        if original is not None:
            draw_section(ax, plane, value, fs=original, color="k", lw=0.8, ls=":")
        for n, fs in enumerate(surfaces):
            b = getattr(fs, "band_index", n)
            draw_section(ax, plane, value, fs=fs, color=colours[b % len(colours)], lw=lw)
        ax.set_title(f"{_FIXED[plane]} = {value:.3f} Å⁻¹", fontsize=9)
        ax.tick_params(labelsize=7)
        ax.autoscale_view()
    # legend on the first panel
    ax = axes[0, 0]
    for n, fs in enumerate(surfaces):
        b = getattr(fs, "band_index", n)
        ax.plot([], [], color=colours[b % len(colours)], lw=lw, label=f"band {b + 1}" if hasattr(fs, "band_index") else "folded")
    if original is not None:
        ax.plot([], [], color="k", lw=0.8, ls=":", label="original surface")
    ax.plot([], [], color="k", lw=1.0, label="new zone")
    if original_lattice is not None:
        ax.plot([], [], color="0.65", lw=1.0, label="original zone")
    ax.legend(fontsize=7, loc="upper right")
    if title:
        fig.suptitle(title, fontsize=11)
    return fig, axes
