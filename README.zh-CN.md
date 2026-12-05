# deepseek-hardness

[English](README.md) | **中文**

基于 ORCA 的有机分子氧化还原电位与化学硬度工作流。本仓库同时打包为可复用的智能体技能（`SKILL.md`）和可安装的 Python 命令行工具（`deepseek-hardness`）。

对一个以 XYZ 形式给出的中性/母体分子，本工作流计算三个电子态——母体 P、自由基阴离子 P⁻、自由基阳离子 P⁺——每个态先经 PBE0-D4/def2-SVP/SMD 几何优化与频率分析，再在最优构型上做 PBE0-D4/def2-TZVPP/SMD 单点能，并组装得到：

- 各态液相 Gibbs 能量估计 `G = E_SP + (G_OptFreq − E_OptFreq)`；
- 两条 0H⁺/1e⁻ 还原式电对：`P + e⁻ → P⁻` 与 `P⁺ + e⁻ → P`；
- 经显式配置、注明来源的电极参比（`reference_reaction` 或 `absolute_she`）换算的 vs SHE 标准电位（可选）；
- 概念密度泛函（conceptual DFT）描述符：电离能 IP、电子亲和能 EA、化学硬度 η = (IP−EA)/2、Mulliken 电负性 χ = (IP+EA)/2、亲电指数 ω = χ²/(2η)。

本工作流内嵌（vendored）了 `redoxcalc`（organic-redox-orca v0.2.0）的单电子电荷态核心，并在此基础上新增硬度描述符层。不包含原完整 CLI 的已知 E0 Nernst 路径、2H⁺/2e⁻ CHE、Pourbaix、Streamlit GUI 与 PBS/HPC 后端。

## 安装

要求 Python ≥ 3.11，ORCA 6.x 需单独安装（本项目不分发 ORCA）。RDKit 为可选项。

```powershell
python -m pip install -e ".[smiles]"
deepseek-hardness molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --plan-only
```

ORCA 可执行文件按以下顺序定位：settings YAML 中的 `orca.executable` → 环境变量 `ORCA_EXE` → `ORCA_DIR` → `PATH` 中的 `orca`。例如：

```powershell
$env:ORCA_EXE = 'D:\ORCA\orca.exe'
deepseek-hardness molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --yes
deepseek-hardness hardness --results results/example/molecule_redox_results.json
```

仓库根目录下的两个 `scripts/` 脚本无需 pip 安装即可运行：

```powershell
python scripts/redox_run.py molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --plan-only
python scripts/derive_hardness.py --results results/example/molecule_redox_results.json
```

其中 `derive_hardness.py` 仅依赖 Python 标准库。

## 硬度描述符

工作流按还原式约定存储每条电对 `ΔG = G(reduced) − G(oxidized)`，不含电子项。因此描述符读取为：

- `IP = −ΔG(oxidation_couple)`——来自 `P⁺ + e⁻ → P`；
- `EA = −ΔG(reduction_couple)`——来自 `P + e⁻ → P⁻`；

再导出 η、χ 与 ω。这些量是**绝热、液相 Gibbs 描述符**（弛豫构型、SMD 电子溶剂化、有限温热化学），不是 Koopmans 垂直 IP/EA，也不是气相概念 DFT 量。η 及其导出量要求两条电对齐全，默认 `--mode both`（等价 `one-electron`）。

## 电极参比

未配置参比时，输出仅报告 Gibbs 能量、反应 ΔG 与硬度描述符，并明确说明绝对电位尚无法计算。要得到 vs SHE 的电位，需在 settings YAML 中配置 0H⁺/1e⁻ 参比：

- `assets/molecule_reference_settings_template.yaml`——匹配的参比反应循环，
  `E_target = E_ref + (ΔG_ref − ΔG_target)/F`；
- `assets/molecule_absolute_she_template.yaml`——绝对 SHE 约定，
  `E_target = −(ΔG_target − G(e⁻))/F − E_abs(SHE)`。

仅接受零质子、单电子参比；2H⁺/2e⁻ CHE 方程在本工作流中永不使用。所有参比数值必须显式注明来源与不确定度，占位符（null）会被拒绝。

## 仓库结构

```text
SKILL.md                 智能体技能说明
README.md                英文 README
README.zh-CN.md          中文 README（本文件）
LICENSE                  MIT
pyproject.toml
src/redoxcalc/           内嵌的工作流核心 + hardness.py
scripts/
  redox_run.py           免安装的 ORCA 工作流入口
  derive_hardness.py     免安装的描述符导出脚本
references/
  methodology.md         科学依据、符号约定与局限
  workflow-details.md    ORCA 模板、判定规则与排错
assets/
  molecule_settings.yaml
  molecule_reference_settings_template.yaml
  molecule_absolute_she_template.yaml
  example_neutral.xyz    对苯二酚组成夹具（仅作示例）
```

## 局限

示例 XYZ 仅为组成夹具，并非 ORCA 计算结果。本工作流不作基准验证或预测精度声明。模型为固定物种模型：不枚举质子化态、不计算 pKa、不报告表观/条件电位。虚频与自旋污染警告会被如实报告，不会被静默忽略。电位的不确定度仅覆盖所配置参比输入，不包含目标体系 DFT/模型误差。

## 许可

MIT — 见 [LICENSE](LICENSE)。
