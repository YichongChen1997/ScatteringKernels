#!/usr/bin/env python3
"""Data for the banner of README.md (banner.tex). Called by make_figs.sh.

    python3 banner_data.py OUT_DIR

Reads SPARTA_input/events/dvsm_events.txt, the library of reflected
velocities from the Ar-Pt molecular beam runs, and takes the beam at EPS eV
and THETA degrees from the surface normal. Writes into OUT_DIR:

  lobe.dat     the lobe drawn in the banner, as x y pairs. It is the
               distribution of the angle between the outward normal and the
               reflected velocity projected onto the plane of incidence
               (positive towards the forward direction), estimated with a
               Gaussian kernel of WIDTH degrees and divided by its largest
               value, which gives the radius.
  numbers.tex  THETA and the direction of the peak, for banner.tex.

Only the Python standard library is used.
"""
import math
import sys
from pathlib import Path

EPS = 1.0     # eV
THETA = 60.0  # degrees from the normal
WIDTH = 4.0   # degrees, standard deviation of the kernel
STEP = 0.75   # degrees between the points of the curve

ROOT = Path(__file__).resolve().parents[2]
LIBRARY = ROOT / "SPARTA_input" / "events" / "dvsm_events.txt"


def read_bin(path, eps, theta):
    """Reflected velocities (vx, vy, vz) of the bin (eps, theta)."""
    tokens = []
    with open(path) as f:
        for line in f:
            tokens += line.split("#")[0].split()
    it = iter(tokens)
    n_eps, n_theta = int(next(it)), int(next(it))
    for _ in range(n_eps + n_theta):
        next(it)
    for _ in range(n_eps * n_theta):
        e, t, n = float(next(it)), float(next(it)), int(next(it))
        next(it)  # p_trap
        v = [(float(next(it)), float(next(it)), float(next(it))) for _ in range(n)]
        if e == eps and t == theta:
            return v
    raise SystemExit(f"no bin at {eps} eV, {theta} deg in {path}")


def main():
    out = Path(sys.argv[1])
    velocities = read_bin(LIBRARY, EPS, THETA)
    angles = [math.degrees(math.atan2(vx, vz)) for vx, _, vz in velocities]

    grid = [-90.0 + STEP * i for i in range(int(round(180.0 / STEP)) + 1)]
    density = [sum(math.exp(-0.5 * ((g - a) / WIDTH) ** 2) for a in angles) for g in grid]
    top = max(density)
    peak = grid[density.index(top)]

    points = [(0.0, 0.0)]
    for g, d in zip(grid, density):
        r = d / top
        if r >= 0.004:
            points.append((r * math.sin(math.radians(g)), r * math.cos(math.radians(g))))
    points.append((0.0, 0.0))
    with open(out / "lobe.dat", "w") as f:
        f.write("# do not edit: written by banner_data.py\n")
        for x, y in points:
            f.write(f"{x:.5f} {y:.5f}\n")

    with open(out / "numbers.tex", "w") as f:
        f.write("% do not edit: written by banner_data.py\n")
        f.write(f"\\newcommand{{\\ThetaIn}}{{{THETA:g}}}\n")
        f.write(f"\\newcommand{{\\ThetaPeak}}{{{peak:g}}}\n")
    print(f"banner: {len(velocities)} reflected atoms at {EPS:g} eV and {THETA:g} deg, "
          f"peak at {peak:g} deg")


if __name__ == "__main__":
    main()
