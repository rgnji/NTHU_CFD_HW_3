"""
Plot streamlines with arrows for the lid-driven cavity results.

The CSV files are the ones written by solvers::incompressible::write():

    x,y,u,v,p

one row per cell centre of a uniform orthogonal mesh.

Usage:
    python plot_streamlines.py                          # grid of result_<mesh>_<Re>.csv in the current folder
    python plot_streamlines.py path/to/results          # same, in another folder
    python plot_streamlines.py path/to/result.csv       # a single file
    python plot_streamlines.py path --meshes 41 81 --re 100 400
    python plot_streamlines.py path --pattern "U_{mesh}_{re}.csv" -o fig.png
    python plot_streamlines.py path --background p      # colour the background by pressure
"""

import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


DEFAULT_MESHES = [81, 161]
DEFAULT_REYNOLDS = [100, 1000, 5000]
DEFAULT_PATTERN = "result_{mesh}_{re}.csv"


def read_field(path):
    """Return x, y, u, v, p (1D arrays) from a CSV with a header line."""
    data = np.genfromtxt(path, delimiter=",", names=True)
    names = data.dtype.names
    return tuple(data[n] for n in names[:5])


def to_grid(x, y, *fields):
    """
    Put cell-centre data on a 2D grid.

    The rows of the CSV may be in any order, so every value is placed with
    the index of its own x and y instead of a plain reshape.
    Returns the 1D grid coordinates and one (ny, nx) array per field.
    """
    xs = np.unique(np.round(x, 10))
    ys = np.unique(np.round(y, 10))
    i = np.searchsorted(xs, np.round(x, 10))
    j = np.searchsorted(ys, np.round(y, 10))

    grids = []
    for f in fields:
        g = np.full((len(ys), len(xs)), np.nan)
        g[j, i] = f
        grids.append(g)

    if any(np.isnan(g).any() for g in grids):
        raise ValueError("the cell centres do not form a complete structured grid")

    return xs, ys, grids


def draw(ax, path, background, density, arrowsize, levels):
    """Draw background colour and streamlines of one result file."""
    x, y, u, v, p = read_field(path)
    xs, ys, (U, V, P) = to_grid(x, y, u, v, p)
    speed = np.hypot(U, V)

    if background == "p":
        field, label = P - np.mean(P), r"$p - \bar{p}$"
    else:
        field, label = speed, r"$|\mathbf{U}|$"

    cf = ax.contourf(xs, ys, field, levels=levels, cmap="viridis", extend="both")

    # streamplot needs evenly spaced 1D coordinates, which a uniform mesh has
    ax.streamplot(
        xs, ys, U, V,
        density=density,
        color="white",
        linewidth=0.7,
        arrowsize=arrowsize,
        arrowstyle="-|>",
        broken_streamlines=True,
    )

    # Centre of the primary vortex: smallest speed away from the walls
    nx, ny = len(xs), len(ys)
    inner = speed[ny // 5: -ny // 5, nx // 5: -nx // 5]
    jj, ii = np.unravel_index(np.argmin(inner), inner.shape)
    xc, yc = xs[ii + nx // 5], ys[jj + ny // 5]
    ax.plot(xc, yc, "r+", markersize=9, markeredgewidth=1.5)
    ax.text(0.03, 0.03, f"vortex centre\n({xc:.3f}, {yc:.3f})",
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8, family="monospace",
            bbox=dict(boxstyle="round,pad=0.3",
                      facecolor="white", alpha=0.85, edgecolor="0.6"))

    return cf, label


def setup_axis(ax, title):
    ax.set_aspect("equal")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_title(title)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("path", nargs="?", default=".",
                        help="folder with the CSV files, or a single CSV file")
    parser.add_argument("-o", "--output", default="streamlines.png",
                        help="output image name")
    parser.add_argument("--meshes", type=int, nargs="+", default=DEFAULT_MESHES,
                        help="number of nodes per direction (rows of the figure)")
    parser.add_argument("--re", type=float, nargs="+", default=DEFAULT_REYNOLDS,
                        help="Reynolds numbers (columns of the figure)")
    parser.add_argument("--pattern", default=DEFAULT_PATTERN,
                        help="file name pattern with {mesh} and {re}")
    parser.add_argument("--background", choices=["speed", "p"], default="speed",
                        help="field used for the background colour")
    parser.add_argument("--density", type=float, default=1.4,
                        help="streamline density passed to streamplot")
    parser.add_argument("--arrowsize", type=float, default=1.0,
                        help="arrow size passed to streamplot")
    args = parser.parse_args()

    path = Path(args.path)
    levels = 21 if args.background == "p" else np.linspace(0.0, 1.0, 21)

    # ---- single file ------------------------------------------------------
    if path.is_file():
        fig, ax = plt.subplots(figsize=(6, 5.4), constrained_layout=True)
        setup_axis(ax, path.stem)
        cf, label = draw(ax, path, args.background, args.density, args.arrowsize, levels)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        fig.colorbar(cf, ax=ax, shrink=0.9, label=label)
        out = path.with_name(args.output)

    # ---- grid of meshes x Reynolds numbers --------------------------------
    else:
        nr, nc = len(args.meshes), len(args.re)
        fig, axes = plt.subplots(nr, nc,
                                 figsize=(4.2 * nc, 4.0 * nr),
                                 sharex=True, sharey=True,
                                 squeeze=False, constrained_layout=True)
        cf, label = None, None

        for r, mesh in enumerate(args.meshes):
            for c, re in enumerate(args.re):
                ax = axes[r, c]
                re_str = f"{re:g}"
                csv_path = path / args.pattern.format(mesh=mesh, re=re_str)
                setup_axis(ax, f"mesh {mesh}$\\times${mesh},  Re = {re_str}")

                if csv_path.exists():
                    cf, label = draw(ax, csv_path, args.background,
                                     args.density, args.arrowsize, levels)
                else:
                    ax.text(0.5, 0.5, f"missing\n{csv_path.name}",
                            ha="center", va="center", transform=ax.transAxes)

                if r == nr - 1:
                    ax.set_xlabel("x")
                if c == 0:
                    ax.set_ylabel("y")

        if cf is not None:
            fig.colorbar(cf, ax=axes, shrink=0.9, label=label)
        out = path / args.output

    fig.savefig(out, dpi=200)
    print(f"Saved {out}")
    plt.show()


if __name__ == "__main__":
    main()
