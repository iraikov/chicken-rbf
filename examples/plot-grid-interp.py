"""Plots the output of grid-interp.scm.

Reads the CSV files grid-<basis>.csv written by grid-interp.scm from a
directory and writes two figures to the same directory:

  grid-<basis>.png  the true function, the interpolant with the
                    training points marked, and the error, for the
                    first basis given
  grid-errors.png   the error f_interp - f_true for every basis, on a
                    shared color scale

Usage:

  csi -s grid-interp.scm ga grid-ga.csv     (and likewise mq, imq, tp)
  python plot-grid-interp.py [DIRECTORY [BASIS ...]]

DIRECTORY defaults to the current directory.  The bases default to
mq, imq, tp and ga; a basis without a CSV file is skipped.  Requires
pandas and matplotlib.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

BASIS_NAMES = {
    "mq": "multiquadric",
    "imq": "inverse multiquadric",
    "tp": "thin-plate",
    "ga": "Gaussian",
}


def as_grid(df, column):
    """Returns COLUMN of DF as a table indexed by y, with x as columns."""
    return df.pivot(index="y", columns="x", values=column)


def plot_basis(df, basis, path):
    """Plots the true function, the interpolant and the error side by side."""
    fig, axs = plt.subplots(1, 3, figsize=(15, 4))
    for ax, column in zip(axs, ["f_true", "f_interp", "error"]):
        grid = as_grid(df, column)
        im = ax.pcolormesh(grid.columns, grid.index, grid.values, shading="auto")
        ax.set_title(column)
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax)
    nodes = df[df.node == 1]
    axs[1].scatter(nodes.x, nodes.y, s=4, c="k")
    fig.suptitle(f"{BASIS_NAMES.get(basis, basis)} ({basis}) basis")
    fig.savefig(path, dpi=110, bbox_inches="tight")
    plt.close(fig)


def plot_errors(frames, path):
    """Plots the error of each basis on one symmetric color scale."""
    errors = {b: as_grid(df, "error") for b, df in frames.items()}
    limit = max(e.abs().values.max() for e in errors.values())
    fig, axs = plt.subplots(1, len(errors), figsize=(5 * len(errors), 4.2),
                            constrained_layout=True, squeeze=False)
    for ax, (basis, err) in zip(axs[0], errors.items()):
        im = ax.pcolormesh(err.columns, err.index, err.values, shading="auto",
                           cmap="RdBu_r", vmin=-limit, vmax=limit)
        nodes = frames[basis][frames[basis].node == 1]
        ax.scatter(nodes.x, nodes.y, s=3, c="k")
        ax.set_title(f"{basis}: max |error| = {err.abs().values.max():.3f}")
        ax.set_aspect("equal")
    fig.colorbar(im, ax=axs[0].tolist(), label="f_interp - f_true")
    fig.savefig(path, dpi=110, bbox_inches="tight")
    plt.close(fig)


def main(argv):
    directory = argv[1] if len(argv) > 1 else "."
    bases = argv[2:] or ["mq", "imq", "tp", "ga"]
    frames = {}
    for basis in bases:
        csv = os.path.join(directory, f"grid-{basis}.csv")
        if os.path.exists(csv):
            frames[basis] = pd.read_csv(csv)
    if not frames:
        sys.exit(f"no grid-<basis>.csv files for {' '.join(bases)} in {directory}")
    first = next(iter(frames))
    plot_basis(frames[first], first, os.path.join(directory, f"grid-{first}.png"))
    plot_errors(frames, os.path.join(directory, "grid-errors.png"))


if __name__ == "__main__":
    main(sys.argv)
