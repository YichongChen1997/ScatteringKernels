<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/banner_dark.svg">
    <img src="docs/figures/banner_light.svg" width="100%" alt="ScatteringKernels. An argon atom strikes a platinum surface at 60 degrees from the normal, and a lobe shows the directions in which 2217 such atoms leave the surface in molecular dynamics.">
  </picture>
  <p><b>Gas–surface scattering, from molecular dynamics to DSMC</b></p>
  <p>
    <a href="LICENSE.md"><img alt="Licence: GPL-3.0" src="https://img.shields.io/badge/licence-GPL--3.0-57606A"></a>
    <a href="https://github.com/YichongChen1997/ScatteringKernels/tags"><img alt="Latest version" src="https://img.shields.io/github/v/tag/YichongChen1997/ScatteringKernels?label=version&color=57606A"></a>
    <a href="https://github.com/YichongChen1997/ScatteringKernels/actions/workflows/ci.yml"><img alt="Checks" src="https://github.com/YichongChen1997/ScatteringKernels/actions/workflows/ci.yml/badge.svg?branch=main"></a>
    <a href="https://www.lammps.org"><img alt="Molecular dynamics with LAMMPS" src="https://img.shields.io/badge/MD-LAMMPS-8070B0"></a>
    <a href="https://sparta.github.io"><img alt="DSMC with SPARTA" src="https://img.shields.io/badge/DSMC-SPARTA-008489"></a>
  </p>
  <p>
    <a href="https://doi.org/10.1016/j.fuel.2022.123259"><img alt="Fuel 2022" src="https://img.shields.io/badge/Fuel-2022-4A3F7D"></a>
    <a href="https://doi.org/10.1017/jfm.2023.496"><img alt="J. Fluid Mech. 2023" src="https://img.shields.io/badge/J._Fluid_Mech.-2023-4A3F7D"></a>
    <a href="https://doi.org/10.1103/PhysRevE.109.065308"><img alt="Phys. Rev. E 2024" src="https://img.shields.io/badge/Phys._Rev._E-2024-4A3F7D"></a>
    <a href="https://doi.org/10.7488/era/5430"><img alt="PhD thesis 2024" src="https://img.shields.io/badge/PhD_thesis-2024-4A3F7D"></a>
    <a href="https://doi.org/10.1016/j.taml.2026.100738"><img alt="Theor. Appl. Mech. Lett. 2027" src="https://img.shields.io/badge/Theor._Appl._Mech._Lett.-2027-005A5E"></a>
  </p>
  <p>
    <a href="#checks">What can be checked</a>
    · <a href="#start">Getting started</a>
    · <a href="#layout">Directories</a>
    · <a href="#papers">Papers</a>
    · <a href="README_zh-CN.md">简体中文</a>
  </p>
</div>

When a gas is rarefied, the force and the heat that it exchanges with a body depend on how each molecule leaves the surface after striking it. This repository follows that problem from molecular dynamics (MD) to the flow solver. It holds the MD set-ups in which a gas scatters from a given surface, the programs that reduce the trajectories to accommodation coefficients and scattering statistics, and the wall models that pass these on to direct simulation Monte Carlo (DSMC).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/chain_dark.svg">
  <img src="docs/figures/chain_light.svg" width="100%" alt="The chain covered by this repository, from left to right: surface, molecular dynamics, scattering data, wall model and DSMC. The directory that holds each step is written under it. The papers in Fuel (2022), J. Fluid Mech. (2023) and Phys. Rev. E (2024) and the PhD thesis (2024) span the first three steps; the paper in Theor. Appl. Mech. Lett. (2027) spans the last four.">
</picture>

The MD runs use [LAMMPS](https://www.lammps.org) and the DSMC runs use [SPARTA](https://sparta.github.io). Neither solver is distributed here.

<a id="checks"></a>

## What can be checked

Each line below is a check that can be run on a fresh clone, with what it should return. The checks need make, a C++ compiler, Python 3, bash, perl, gzip and either sha256sum or shasum. Two of them also run LAMMPS and are started as shown under the tables.

**Chen et al. (2027), *Theor. Appl. Mech. Lett.*** Ar on Pt, from a molecular beam to DSMC of a cylinder and a flat plate.

| Check | Should give |
|---|---|
| `python3 SPARTA_input/tools/fm_analytic.py`<br>a few seconds | A drag coefficient of 2.073 for the fully diffuse cylinder in free-molecular flow. The run at *Kn* = 10 in the paper agrees with it to within 1% (Section 4.2). |
| the beam on a small slab<br>LAMMPS on one core, about 6 min | α<sub>t</sub> = 0.465 ± 0.027 from the 495 atoms that return, out of 500 fired at 1 eV and 30° at a 1600-atom slab. In the production run at the same energy and angle, 2499 of 2500 atoms return from the full slab and α<sub>t</sub> = 0.479 ± 0.013. That run is one of the 25 conditions from which the tables in `SPARTA_input/tables` are built. |

**Chen (2024), PhD thesis, Chapter 3.** Ar between two Pt walls at 300 K.

| Check | Should give |
|---|---|
| `make test`<br>under a minute | The output files and exit codes of 20 of the 21 programs in `tools/`, run on the first 80 frames of the trajectory, agree with the stored ones, numbers to a relative tolerance of 10<sup>−6</sup>. `pp_meas_Contours` is left out because it needs several gigabytes of memory. `pp_meas_Traj` crashes on this input, in the stored run as well (KI-7 in [docs/legacy_tools.md](docs/legacy_tools.md)). |
| the channel case on a small box, all 1151 frames<br>LAMMPS under MPI on four cores, about 8 min | For the bottom wall, by least squares over all collisions, tangential momentum, normal momentum, normal energy and energy accommodation coefficients of 0.496, 0.670, 0.648 and 0.265, against 0.49, 0.67, 0.63 and 0.26 in Fig. 3.4 of the thesis. The box is 43 Å wide and holds 278 Ar atoms, and the gas–gas interaction is switched off as in the thesis; the edits to the published decks are listed in [EDITS.md](tests/reference/R3_channel_mini/EDITS.md). The stored values are in `tests/reference/R3_channel_mini/full/expected.json`. |

**Chen et al. (2022), *Fuel*.** Methane on kerogen.

| Check | Should give |
|---|---|
| `make test` | The same comparison for 19 programs on a short copy of the case. They read its 11-column dump as if it had 16 columns, so this protects the build and is not a check of the physics. |

The two LAMMPS checks start from the inputs as they were published, in a checkout of tag `v2.0.0`:

```bash
git fetch --depth 1 origin tag v2.0.0        # only after a clone with --depth 1
git worktree add --detach ../sk-v2 v2.0.0
run=$(mktemp -d)
bash tests/reference/R1_beam_mini/make.sh ../sk-v2 "$run/R1"
bash tests/reference/R3_channel_mini/make.sh ../sk-v2 "$run/R3" "$run/R3_out"
```

The beam script rewrites the stored answers in `tests/reference/R1_beam_mini` in place, so `git diff` afterwards shows how far another LAMMPS build has moved them. The channel script writes to `$run/R3_out`, where `full/expected.json` holds the coefficients. The tolerances, and the build with which the stored answers were made, are given in [tests/reference](tests/reference/README.md).

The beam runs, the wall models and the DSMC cases of the 2027 paper are in `LAMMPS_input/Beam_ArPt`, `SPARTA_src` and `SPARTA_input`. The channel case of the thesis uses `initialisation/TypeOfWalls/Explicit_layered`, `LAMMPS_input/Explicit_layered` and `tools`, and the kerogen case is `examples/Kerogen`.

Two set-ups have no stored answer yet: the rough walls of Chen et al. (2024), which are generated in `initialisation/SurfGenerator` and `initialisation/TypeOfWalls/Explicit_roughness`, and the adsorbed layers in `examples/Fixed_adsorbate` and `examples/Contaminated_adsorbate`.

<a id="start"></a>

## Getting started

```bash
git clone --depth 1 https://github.com/YichongChen1997/ScatteringKernels.git
cd ScatteringKernels
make            # compiles every tools/*.cpp into build/bin/
make test       # runs them on the stored trajectories and compares the output
python3 SPARTA_input/tools/fm_analytic.py
```

`--depth 1` leaves out about 130 MB of history. The wall models for SPARTA are built as described in [SPARTA_src](SPARTA_src/README.md), and the DSMC cases are run as described in [SPARTA_input](SPARTA_input/README.md).

<a id="layout"></a>

## What is in each directory

| Directory | Contents |
|---|---|
| `initialisation` | pre-processing of the MD configuration: types of wall, rough surfaces, patterns of incidence |
| `LAMMPS_input` | LAMMPS input scripts for a gas between explicit walls |
| `LAMMPS_input/Beam_ArPt` | molecular beam runs for Ar on Pt, and the scripts that build the tables for SPARTA |
| `LAMMPS_src` | scattering kernels implemented as a wall in LAMMPS |
| `examples` | three test problems: fixed adsorbate, contaminated surface, kerogen |
| `tools` | post-processing of LAMMPS dump files, described in [docs/legacy_tools.md](docs/legacy_tools.md) |
| `SPARTA_src` | three wall models for SPARTA that take the reflection law from MD |
| `SPARTA_input` | SPARTA input decks, the Ar–Pt tables and event library, and the post-processing |
| `tests` | reference answers and regression checks |
| `scripts` | helper scripts, including `scripts/rundir.mk` for simulation directories |
| `docs` | documentation, and the sources of the two figures above in `docs/figures`. The lobe in the banner is the molecular dynamics of the beam at 1 eV and 60° in `SPARTA_input/events` |
| `Makefile` | builds the programs in `tools/` and runs the regression checks |

![Flowchart showing the steps involved in an MD simulation of gas-surface interactions using LAMMPS.](FlowChart.png)

## Building the post-processing tools

The programs in `tools/` read LAMMPS dump files and write accommodation
coefficients, velocity and angle distributions, density profiles and more.
They need only a C++ compiler and make:

```bash
make            # compiles every tools/*.cpp into build/bin/
make test       # checks the repository, then runs the tools on stored reference dumps
make help       # the other targets
```

The programs are compiled with no flags, as they were for the published
results. [docs/legacy_tools.md](docs/legacy_tools.md) explains what each one
computes, which files it reads and writes, how to fill in
`Specification.dat`, and the known issues.

<a id="papers"></a>

## Papers

This code is open source and provided freely. We would appreciate it if scientific work done using this code includes an explicit acknowledgment and cites the following references, which served as a basis for this code:

Chen, Y., Xiao, T., Meng, B., Zhang, G., Wang, Y., Wang, X. and Zhang, Y., 2027. Structural limitations of gas–surface scattering kernels for rarefied hypersonic aerothermodynamic prediction. [*Theoretical and Applied Mechanics Letters*, 17(1), p.100738.](https://doi.org/10.1016/j.taml.2026.100738)

Chen, Y., Gibelli, L. and Borg, M.K., 2024. Impact of random nanoscale roughness on gas-scattering dynamics. [*Physical Review E*, 109(6), p.065308.](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.109.065308)

Chen, Y., 2024. Molecular dynamics modelling of gas–surface interactions. [PhD thesis, The University of Edinburgh.](https://doi.org/10.7488/era/5430)

Chen, Y., Gibelli, L., Li, J. and Borg, M.K., 2023. Impact of surface physisorption on gas scattering dynamics. [*Journal of Fluid Mechanics*, 968, p.A4.](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/impact-of-surface-physisorption-on-gas-scattering-dynamics/F5365B8E1F4B8B7ECADC44DC1766B5B8)

Chen, Y., Li, J., Datta, S., Docherty, S.Y., Gibelli, L. and Borg, M.K., 2022. Methane scattering on porous kerogen surfaces and its impact on mesopore transport in shale. [*Fuel*, 316, p.123259.](https://www.sciencedirect.com/science/article/abs/pii/S0016236122001284)

The same list is in [CITATION.cff](CITATION.cff), which GitHub reads for the "Cite this repository" button. The code and data of the papers of 2022 and 2023, as they were published, are archived in Edinburgh DataShare at https://doi.org/10.7488/ds/3278 and https://doi.org/10.7488/ds/7473.

## Licence

GNU General Public License, version 3. See [LICENSE.md](LICENSE.md).
