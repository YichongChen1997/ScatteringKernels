<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/banner_dark.svg">
    <img src="docs/figures/banner_light.svg" width="100%" alt="ScatteringKernels。一个氩原子以偏离法线 60 度的方向撞上铂表面，图中的瓣形给出分子动力学里 2217 个这样的原子离开表面的方向。">
  </picture>
  <p><b>气体–表面散射：从分子动力学到 DSMC</b></p>
  <p>
    <a href="LICENSE.md"><img alt="许可：GPL-3.0" src="https://img.shields.io/badge/%E8%AE%B8%E5%8F%AF-GPL--3.0-57606A"></a>
    <a href="https://github.com/YichongChen1997/ScatteringKernels/tags"><img alt="最新版本" src="https://img.shields.io/github/v/tag/YichongChen1997/ScatteringKernels?label=%E7%89%88%E6%9C%AC&color=57606A"></a>
    <a href="https://github.com/YichongChen1997/ScatteringKernels/actions/workflows/ci.yml"><img alt="检查" src="https://github.com/YichongChen1997/ScatteringKernels/actions/workflows/ci.yml/badge.svg?branch=main"></a>
    <a href="https://www.lammps.org"><img alt="分子动力学用 LAMMPS" src="https://img.shields.io/badge/MD-LAMMPS-8070B0"></a>
    <a href="https://sparta.github.io"><img alt="DSMC 用 SPARTA" src="https://img.shields.io/badge/DSMC-SPARTA-008489"></a>
  </p>
  <p>
    <a href="https://doi.org/10.1016/j.fuel.2022.123259"><img alt="Fuel 2022" src="https://img.shields.io/badge/Fuel-2022-4A3F7D"></a>
    <a href="https://doi.org/10.1017/jfm.2023.496"><img alt="J. Fluid Mech. 2023" src="https://img.shields.io/badge/J._Fluid_Mech.-2023-4A3F7D"></a>
    <a href="https://doi.org/10.1103/PhysRevE.109.065308"><img alt="Phys. Rev. E 2024" src="https://img.shields.io/badge/Phys._Rev._E-2024-4A3F7D"></a>
    <a href="https://doi.org/10.7488/era/5430"><img alt="PhD thesis 2024" src="https://img.shields.io/badge/PhD_thesis-2024-4A3F7D"></a>
    <a href="https://doi.org/10.1016/j.taml.2026.100738"><img alt="Theor. Appl. Mech. Lett. 2027" src="https://img.shields.io/badge/Theor._Appl._Mech._Lett.-2027-005A5E"></a>
  </p>
  <p>
    <a href="#checks">能核对什么</a>
    · <a href="#start">快速开始</a>
    · <a href="#layout">各目录的内容</a>
    · <a href="#papers">文章</a>
    · <a href="README.md">English</a>
  </p>
</div>

气体稀薄时，它与物体之间交换的力和热取决于每个分子撞上表面之后怎样离开。本仓库沿着这个问题，从分子动力学（MD）做到流动求解器，包含三部分：气体在给定表面上散射的 MD 算例，把轨迹整理成适应系数和散射统计量的程序，以及把这些结果交给直接模拟蒙特卡洛（DSMC）的壁面模型。

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/chain_dark.svg">
  <img src="docs/figures/chain_light.svg" width="100%" alt="本仓库覆盖的链条，从左到右依次是表面、分子动力学、散射数据、壁面模型和 DSMC，每一环下面写着它所在的目录。Fuel（2022）、J. Fluid Mech.（2023）、Phys. Rev. E（2024）三篇文章和博士论文（2024）覆盖前三环，Theor. Appl. Mech. Lett.（2027）一文覆盖后四环。">
</picture>

MD 用 [LAMMPS](https://www.lammps.org)，DSMC 用 [SPARTA](https://sparta.github.io)，仓库里不带这两个求解器。

<a id="checks"></a>

## 能核对什么

下面每一行是一项可以在新克隆的仓库里运行的检查，以及它应当给出的结果。这些检查需要 make、C++ 编译器、Python 3、bash、perl、gzip，以及 sha256sum 或 shasum。其中两项还要运行 LAMMPS，启动方法见表后。

**Chen 等（2027），*Theor. Appl. Mech. Lett.*** Ar 在 Pt 表面，从分子束到圆柱和平板的 DSMC。

| 检查 | 应得到 |
|---|---|
| `python3 SPARTA_input/tools/fm_analytic.py`<br>几秒 | 自由分子流中完全漫反射圆柱的阻力系数 2.073。文章里 *Kn* = 10 的算例与它相差不超过 1%（4.2 节）。 |
| 小块 Pt 板上的分子束<br>LAMMPS，单核，约 6 分钟 | 向 1600 个原子的 Pt 板以 1 eV、30° 入射 500 个原子，返回 495 个，由它们得到 α<sub>t</sub> = 0.465 ± 0.027。同一能量和角度的正式算例在完整的 Pt 板上入射 2500 个原子，返回 2499 个，α<sub>t</sub> = 0.479 ± 0.013。`SPARTA_input/tables` 里的表由 25 个工况生成，这是其中之一。 |

**Chen（2024），博士论文第 3 章。** 300 K 下两块 Pt 壁面之间的 Ar。

| 检查 | 应得到 |
|---|---|
| `make test`<br>不到一分钟 | `tools/` 的 21 个程序中有 20 个在轨迹的前 80 帧上运行，输出文件和退出码与参考答案一致，数值的相对容差为 10<sup>−6</sup>。`pp_meas_Contours` 需要几个 GB 的内存，默认不运行。`pp_meas_Traj` 在这份输入上会崩溃，生成参考答案的那次运行也是如此（见 [docs/legacy_tools.md](docs/legacy_tools.md) 的 KI-7）。 |
| 小盒子里的通道算例，全部 1151 帧<br>LAMMPS，MPI 四核，约 8 分钟 | 对下壁面的全部碰撞做最小二乘，切向动量、法向动量、法向能量和能量适应系数为 0.496、0.670、0.648 和 0.265，博士论文图 3.4 给出的是 0.49、0.67、0.63 和 0.26。盒子宽 43 Å，含 278 个 Ar 原子，气体原子之间的相互作用按论文的做法关闭；对已发表输入文件的改动列在 [EDITS.md](tests/reference/R3_channel_mini/EDITS.md)。参考值在 `tests/reference/R3_channel_mini/full/expected.json`。 |

**Chen 等（2022），*Fuel*。** 甲烷在干酪根表面。

| 检查 | 应得到 |
|---|---|
| `make test` | 对 19 个程序做同样的比较，用的是这个算例的一份短拷贝。这些程序把它 11 列的 dump 文件当成 16 列来读，所以这一项只保证编译结果没有变，不检验物理。 |

两项 LAMMPS 检查从已发表的输入文件出发，也就是标签 `v2.0.0` 的检出：

```bash
git fetch --depth 1 origin tag v2.0.0        # 只有用 --depth 1 克隆时才需要
git worktree add --detach ../sk-v2 v2.0.0
run=$(mktemp -d)
bash tests/reference/R1_beam_mini/make.sh ../sk-v2 "$run/R1"
bash tests/reference/R3_channel_mini/make.sh ../sk-v2 "$run/R3" "$run/R3_out"
```

分子束的脚本会就地改写 `tests/reference/R1_beam_mini` 里的参考答案，运行后用 `git diff` 可以看出换一个 LAMMPS 版本会带来多大差别。通道算例的脚本把结果写到 `$run/R3_out`，系数在其中的 `full/expected.json`。容差和生成参考答案所用的 LAMMPS 版本见 [tests/reference](tests/reference/README.md)。

2027 年一文的分子束算例、壁面模型和 DSMC 算例在 `LAMMPS_input/Beam_ArPt`、`SPARTA_src` 和 `SPARTA_input`。博士论文的通道算例用到 `initialisation/TypeOfWalls/Explicit_layered`、`LAMMPS_input/Explicit_layered` 和 `tools`，干酪根算例是 `examples/Kerogen`。

还有两类算例没有参考答案：Chen 等（2024）的粗糙壁面，由 `initialisation/SurfGenerator` 和 `initialisation/TypeOfWalls/Explicit_roughness` 生成；以及 `examples/Fixed_adsorbate` 和 `examples/Contaminated_adsorbate` 里的吸附层。

<a id="start"></a>

## 快速开始

```bash
git clone --depth 1 https://github.com/YichongChen1997/ScatteringKernels.git
cd ScatteringKernels
make            # 把 tools/*.cpp 逐个编译到 build/bin/
make test       # 在存档的轨迹上运行这些程序，并与参考答案比较
python3 SPARTA_input/tools/fm_analytic.py
```

加 `--depth 1` 可以不下载约 130 MB 的历史。SPARTA 壁面模型的编译方法见 [SPARTA_src](SPARTA_src/README.md)，DSMC 算例的运行方法见 [SPARTA_input](SPARTA_input/README.md)。这两份说明和 `docs/`、`tests/` 里的文档只有英文版。

<a id="layout"></a>

## 各目录的内容

| 目录 | 内容 |
|---|---|
| `initialisation` | MD 构型的前处理：壁面类型、粗糙表面、入射方式 |
| `LAMMPS_input` | 气体在显式壁面之间的 LAMMPS 输入脚本 |
| `LAMMPS_input/Beam_ArPt` | Ar 在 Pt 表面的分子束算例，以及为 SPARTA 生成表格的脚本 |
| `LAMMPS_src` | 在 LAMMPS 里以壁面形式实现的散射核 |
| `examples` | 三个测试算例：固定吸附质、受污染表面、干酪根 |
| `tools` | LAMMPS dump 文件的后处理程序，说明见 [docs/legacy_tools.md](docs/legacy_tools.md) |
| `SPARTA_src` | 三个 SPARTA 壁面模型，反射规律取自 MD |
| `SPARTA_input` | SPARTA 输入文件、Ar–Pt 的表格和事件库，以及后处理 |
| `tests` | 参考答案和回归检查 |
| `scripts` | 辅助脚本，其中 `scripts/rundir.mk` 用在算例目录里 |
| `docs` | 文档，以及上面两张图的源文件（`docs/figures`）。页首图里的瓣形是 `SPARTA_input/events` 中 1 eV、60° 分子束的 MD 结果 |
| `Makefile` | 编译 `tools/` 里的程序并运行回归检查 |

![用 LAMMPS 做气体–表面相互作用 MD 模拟的步骤流程图。](FlowChart.png)

## 编译后处理程序

`tools/` 里的程序读取 LAMMPS 的 dump 文件，输出适应系数、速度分布和角分布、密度剖面等。它们只需要 C++ 编译器和 make：

```bash
make            # 把 tools/*.cpp 逐个编译到 build/bin/
make test       # 先检查仓库，再在存档的参考轨迹上运行这些程序
make help       # 其余的目标
```

这些程序编译时不加任何选项，和得到已发表结果时一样。[docs/legacy_tools.md](docs/legacy_tools.md) 说明了每个程序算什么、读写哪些文件、`Specification.dat` 怎么填，以及已知的问题。

<a id="papers"></a>

## 文章

本代码开源并免费提供。使用本代码完成的科研工作，请在文中致谢并引用以下文献，它们是这套代码的基础：

Chen, Y., Xiao, T., Meng, B., Zhang, G., Wang, Y., Wang, X. and Zhang, Y., 2027. Structural limitations of gas–surface scattering kernels for rarefied hypersonic aerothermodynamic prediction. [*Theoretical and Applied Mechanics Letters*, 17(1), p.100738.](https://doi.org/10.1016/j.taml.2026.100738)

Chen, Y., Gibelli, L. and Borg, M.K., 2024. Impact of random nanoscale roughness on gas-scattering dynamics. [*Physical Review E*, 109(6), p.065308.](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.109.065308)

Chen, Y., 2024. Molecular dynamics modelling of gas–surface interactions. [PhD thesis, The University of Edinburgh.](https://doi.org/10.7488/era/5430)

Chen, Y., Gibelli, L., Li, J. and Borg, M.K., 2023. Impact of surface physisorption on gas scattering dynamics. [*Journal of Fluid Mechanics*, 968, p.A4.](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/impact-of-surface-physisorption-on-gas-scattering-dynamics/F5365B8E1F4B8B7ECADC44DC1766B5B8)

Chen, Y., Li, J., Datta, S., Docherty, S.Y., Gibelli, L. and Borg, M.K., 2022. Methane scattering on porous kerogen surfaces and its impact on mesopore transport in shale. [*Fuel*, 316, p.123259.](https://www.sciencedirect.com/science/article/abs/pii/S0016236122001284)

同一份清单也在 [CITATION.cff](CITATION.cff) 里，GitHub 页面上的 “Cite this repository” 按钮读的就是它。2022 年和 2023 年两篇文章发表时的代码和数据，存档在 Edinburgh DataShare：https://doi.org/10.7488/ds/3278 和 https://doi.org/10.7488/ds/7473 。

## 许可

GNU 通用公共许可证第 3 版，见 [LICENSE.md](LICENSE.md)。
