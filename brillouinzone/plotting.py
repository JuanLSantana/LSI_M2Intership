"""Matplotlib helpers to draw zones, Fermi surfaces and their cuts."""
from __future__ import annotations

import numpy as np


def draw_zone(ax, bz, color="k", alpha=0.08, edge_alpha=0.6, lw=0.8, offset=(0, 0, 0)):
    """Draw a Brillouin zone (``BrillouinZone``) on a 3D axis."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    off = np.asarray(offset, float)
    polys = [f + off for f in bz.faces]
    pc = Poly3DCollection(polys, facecolor=color, alpha=alpha, edgecolor="none")
    ax.add_collection3d(pc)
    for f in polys:
        loop = np.vstack([f, f[:1]])
        ax.plot(*loop.T, color=color, lw=lw, alpha=edge_alpha)


def draw_surface(ax, fs, color="tab:red", alpha=0.9, by=None, cmap="tab10", lw=0.0):
    """Draw a ``FermiSurface`` on a 3D axis.

    ``by`` can be None (one colour), 'label' (folded copy), 'velocity' (|v|),
    or an array with one value per triangle.
    """
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    tri = fs.triangles
    if by is None:
        fc = color
    else:
        if isinstance(by, str) and by == "label":
            from .folding import fold_classes
            vals = fold_classes(fs).astype(float)
            norm = plt.Normalize(0, max(10, vals.max() + 1))
        elif isinstance(by, str) and by == "velocity":
            vals = np.linalg.norm(fs.velocities[fs.faces].mean(axis=1), axis=1)
            norm = plt.Normalize(vals.min(), vals.max())
        else:
            vals = np.asarray(by, float)
            norm = plt.Normalize(vals.min(), vals.max())
        fc = plt.get_cmap(cmap)(norm(vals))
    pc = Poly3DCollection(tri, facecolors=fc, alpha=alpha, linewidths=lw, edgecolor="k" if lw else "none")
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
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    if bz is not None:
        poly = bz.cross_section(normal, offset)
        if len(poly):
            loop = np.vstack([poly, poly[:1]])
            ax.plot(loop[:, 0], loop[:, 1], color=zone_color, lw=1)
    if fs is not None:
        segs = fs.slice(normal, offset)
        if by == "label" and len(segs):
            from .folding import fold_classes
            # colour each segment by the class of the triangle it came from
            cls = _segment_classes(fs, normal, offset, fold_classes(fs))
            cols = plt.get_cmap(cmap)(cls % 10)
            ax.add_collection(LineCollection(segs[:, :, :2], colors=cols, lw=lw))
        else:
            ax.add_collection(LineCollection(segs[:, :, :2], colors=color, lw=lw))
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
