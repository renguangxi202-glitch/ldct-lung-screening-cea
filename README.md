# Cost-Effectiveness of Annual LDCT Lung Cancer Screening in R

**A reproducible Markov cohort model with deterministic analysis, probabilistic sensitivity analysis (PSA), CEAC, EVPI and publication-ready figures.**

[English](#english) | [中文](#中文)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
![Model](https://img.shields.io/badge/model-Markov%20cohort-1b3a5c)
![PSA](https://img.shields.io/badge/PSA-2%2C000%20simulations-2a9d8f)

---

## English

### Overview

This repository implements a **4-state Markov cohort model in R** to evaluate the cost-effectiveness of **annual low-dose CT (LDCT) screening vs. usual care** for lung cancer among high-risk adults (e.g. older adults with a heavy smoking history).

It walks through the full workflow of a health economic evaluation:

1. **Model construction** — transition matrix, state rewards, half-cycle correction and discounting;
2. **Base-case analysis** — discounted costs, QALYs, incremental cost-effectiveness ratio (ICER) and net monetary benefit (NMB);
3. **One-way sensitivity analysis** — tornado diagram of the key drivers;
4. **Probabilistic sensitivity analysis (PSA)** — 2,000 Monte Carlo simulations with beta/gamma distributions;
5. **Decision uncertainty** — cost-effectiveness plane, cost-effectiveness acceptability curves (CEAC) and expected value of perfect information (EVPI).

### Why this project

Most introductory health-economics R repositories focus on toy Markov examples without PSA, CEAC or EVPI, while full lung-cancer screening health economic models (e.g. `R-ENaBL`) are large research codebases. This project sits in between: a **compact, fully commented, one-command reproducible template** that is specific to LDCT lung-cancer screening, and that is easy to read, adapt and extend.

### Model structure

```mermaid
flowchart LR
  W["Well (no cancer)"] -->|"incidence × stage share"| L["Localized (stage I–II)"]
  W -->|"incidence × stage share"| A["Advanced (stage III–IV)"]
  W -->|"other-cause death"| D["Dead"]
  L -->|"progression"| A
  L -->|"case fatality"| D
  A -->|"case fatality"| D
```

- **Cycle length:** 1 year; **time horizon:** 25 cycles (≈ lifetime for a 60-year-old cohort).
- **Strategies:** *usual care* vs. *annual LDCT screening* (annual screening for the Well state, with adherence and false-positive work-up).
- **Screening effect:** stage shift — among detected cancers the share of localized disease increases from 22% to 62%, adjusted by adherence.
- **Screening harms and costs:** false-positive probability per screening round (10%) with a work-up cost and a one-cycle disutility.
- **Discounting:** 3% per year for costs and QALYs; **half-cycle correction:** trapezoidal rule (averaging start- and end-of-cycle occupancy).

### Parameters

All values are **illustrative**, chosen from ranges reported in the lung-cancer screening and health-economics literature to demonstrate the modelling workflow. They are **not calibrated to any specific health system**.

| Parameter | Base value | PSA distribution | One-way range |
|---|---:|---|---|
| Annual lung-cancer incidence | 0.6% / yr | Beta (mean 0.006, SD 0.001) | 0.3%–0.9% |
| Localized share, usual care | 22% | Beta (0.22, SD 0.05) | 15%–30% |
| Localized share, screening | 62% | Beta (0.62, SD 0.06) | 52%–72% |
| Progression, localized → advanced | 15% / yr | Beta (0.15, SD 0.03) | 8%–22% |
| Case fatality, localized | 7% / yr | Beta (0.07, SD 0.02) | 4%–10% |
| Case fatality, advanced | 35% / yr | Beta (0.35, SD 0.05) | 25%–45% |
| Other-cause mortality | 1.5% / yr | Beta (0.015, SD 0.004) | 0.8%–2.2% |
| Screening adherence | 90% | Beta (0.90, SD 0.03) | 70%–100% |
| False-positive rate per screening round | 10% | Beta (0.10, SD 0.025) | 5%–15% |
| Cost: LDCT screen | $200 | Gamma (mean 200, SD 40) | $100–$350 |
| Cost: false-positive work-up | $500 | Gamma (500, 150) | $250–$800 |
| Cost: localized lung cancer (annual) | $25,000 | Gamma (25,000, 5,000) | $15,000–$35,000 |
| Cost: advanced lung cancer (annual) | $45,000 | Gamma (45,000, 9,000) | $30,000–$60,000 |
| Utility: well | 0.86 | Beta (0.86, SD 0.03) | 0.80–0.90 |
| Utility: localized | 0.70 | Beta (0.70, SD 0.05) | 0.60–0.80 |
| Utility: advanced | 0.50 | Beta (0.50, SD 0.08) | 0.40–0.60 |
| Disutility: false positive (one cycle) | 0.005 | Beta (0.005, SD 0.0015) | 0.002–0.010 |
| Discount rate | 3% / yr | fixed | 0%–5% |

### Results

#### Base case (deterministic, WTP = $100,000/QALY)

| Strategy | Discounted cost (USD) | Discounted QALYs | Incremental cost | Incremental QALYs | ICER (USD/QALY) | Incremental NMB |
|---|---:|---:|---:|---:|---:|---:|
| Usual care | 10,362 | 12.5014 | — | — | — | — |
| Annual LDCT screening | 14,636 | 12.5533 | 4,274 | 0.0519 | **82,366** | **+915** |

Under base-case assumptions annual LDCT screening costs an additional **$4,274** per eligible person and yields **0.0519** additional QALYs, i.e. an **ICER of ≈ $82,400 per QALY gained**. At a willingness-to-pay threshold of $100,000/QALY the incremental net monetary benefit is **+$915 per person**.

#### Probabilistic sensitivity analysis (2,000 simulations)

| Metric | Estimate |
|---|---:|
| Mean incremental cost (95% interval) | $4,276 ($2,380 – $6,623) |
| Mean incremental QALYs (95% interval) | 0.0526 (0.0195 – 0.0959) |
| Mean incremental NMB at $100,000/QALY | $985 |
| P(cost-effective at $50,000/QALY) | 7.1% |
| P(cost-effective at $100,000/QALY) | 69.8% |
| P(cost-effective at $150,000/QALY) | 92.6% |
| EVPI at $100,000/QALY (per person) | $301 |

![Cost-effectiveness plane](outputs/figures/fig2_ce_plane.png)

![CEAC and EVPI](outputs/figures/fig3_ceac_evpi.png)

#### One-way sensitivity analysis

The tornado diagram ranks the parameters by their impact on incremental NMB (at $100,000/QALY). The main drivers are **lung-cancer incidence**, **the cost of an LDCT screen**, **the localized share under screening**, **the progression probability** and **the cost/utility of localized disease**.

![Tornado diagram](outputs/figures/fig4_tornado.png)

#### Markov trace

![Markov trace](outputs/figures/fig1_markov_trace.png)

### Reproducing the results

```bash
git clone https://github.com/renguangxi202-glitch/ldct-lung-screening-cea.git
cd ldct-lung-screening-cea
Rscript R/run_all.R        # ~5 seconds: writes outputs/tables/*.csv and outputs/figures/*.png
Rscript tests/check_model.R # 13 sanity checks on the model
```

Requirements: R ≥ 4.1 and the packages `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `scales`.
The PSA is seeded (`set.seed(20261218)`) so all numbers are exactly reproducible.

### Repository structure

```
ldct-lung-screening-cea/
├── R/
│   ├── 01_parameters.R      # base-case values, PSA distributions, sensitivity ranges, theme
│   ├── 02_markov_model.R    # transition matrix, state rewards, cohort model, CE summary
│   ├── 03_deterministic.R   # base case + one-way sensitivity analysis
│   ├── 04_psa.R             # 2,000 PSA simulations, CEAC, EVPI
│   ├── 05_figures.R         # four publication-ready figures
│   └── run_all.R            # one-command pipeline
├── data/                    # (reserved for user-supplied parameter sets)
├── outputs/
│   ├── figures/             # fig1–fig4 (PNG, 220 dpi)
│   └── tables/              # base case, Markov trace, PSA, CEAC/EVPI, tornado data
├── tests/
│   └── check_model.R        # lightweight model sanity checks
└── README.md
```

### Limitations

- Parameters are illustrative and have not been calibrated or validated against trial data; results should not be used for clinical or policy decisions.
- Other-cause mortality is constant over time; a real analysis would use age- and sex-specific life tables.
- Screening benefit is represented by a simplified stage shift; sensitivity, specificity, overdiagnosis and lead-time bias are not modelled explicitly.
- Costs are state-based annual averages and do not include one-off diagnostic/staging costs or productivity losses.
- The analysis takes a health-system perspective; societal costs, equity and budget impact are out of scope.

### Related open-source projects

- [hesim-dev/hesim](https://github.com/hesim-dev/hesim) — health economic simulation modeling and decision analysis in R
- [giabaio/survHE](https://github.com/giabaio/survHE) — survival analysis in health economic evaluation
- [hesim-dev/rcea](https://github.com/hesim-dev/rcea) — applied cost-effectiveness analysis with R (course materials)
- [Excel-R-tutorials/Markov-model-introduction](https://github.com/Excel-R-tutorials/Markov-model-introduction) — introduction to Markov models for health economic evaluation in R
- [Health-Economics-in-R/CEdecisiontree](https://github.com/Health-Economics-in-R/CEdecisiontree) — cost-effectiveness analysis with decision trees
- [n8thangreen/health_economics_R_packages](https://github.com/n8thangreen/health_economics_R_packages) — curated list of health economics R packages
- [tristansnowsill/R-ENaBL](https://github.com/tristansnowsill/R-ENaBL) — an R implementation of a natural-history lung-cancer screening health economic model

### References

- National Lung Screening Trial Research Team. Reduced lung-cancer mortality with low-dose computed tomographic screening. *N Engl J Med*. 2011;365:395–409. doi:10.1056/NEJMoa1102873
- de Koning HJ, et al. Reduced lung-cancer mortality with volume CT screening in a randomized trial (NELSON). *N Engl J Med*. 2020;382:503–513. doi:10.1056/NEJMoa1911793
- US Preventive Services Task Force. Screening for Lung Cancer: US Preventive Services Task Force Recommendation Statement. *JAMA*. 2021;325(10):962–970. doi:10.1001/jama.2021.1117
- Briggs A, Claxton K, Sculpher M. *Decision Modelling for Health Economic Evaluation*. Oxford University Press; 2006.
- Drummond MF, et al. *Methods for the Economic Evaluation of Health Care Programmes*. 4th ed. Oxford University Press; 2015.

---

## 中文

### 项目简介

本仓库用 **R 语言实现了一个 4 状态 Markov 队列模型**，用于评价高危人群（如长期重度吸烟的中老年人）中**每年一次低剂量 CT（LDCT）筛查 vs. 常规诊疗**的肺癌筛查成本效果。

项目完整覆盖了卫生经济学评价的标准流程：

1. **模型构建** — 转移概率矩阵、状态成本/效用、半周期校正与贴现；
2. **基础案例分析** — 贴现成本、QALY、增量成本效果比（ICER）与净货币收益（NMB）；
3. **单因素敏感性分析** — 龙卷风图展示关键驱动因素；
4. **概率敏感性分析（PSA）** — 2,000 次蒙特卡洛模拟，采用 Beta / Gamma 分布刻画不确定性；
5. **决策不确定性** — 成本效果平面、成本效果可接受曲线（CEAC）与完美信息期望价值（EVPI）。

### 为什么做这个项目

现有 GitHub 上的卫生经济学 R 仓库大多停留在“玩具级”Markov 示例，没有 PSA、CEAC 或 EVPI；而完整的肺癌筛查卫生经济模型（如 `R-ENaBL`）又是庞大的研究级代码。本项目定位在两者之间：**一个专门面向 LDCT 肺癌筛查、结构紧凑、注释完整、一条命令即可复现的模板**，方便阅读、改写和扩展。

### 模型结构

```mermaid
flowchart LR
  W["健康（无肺癌）"] -->|"发病率 × 分期构成"| L["局限期（I–II 期）"]
  W -->|"发病率 × 分期构成"| A["晚期（III–IV 期）"]
  W -->|"其他原因死亡"| D["死亡"]
  L -->|"进展"| A
  L -->|"病死"| D
  A -->|"病死"| D
```

- **周期长度：** 1 年；**研究时限：** 25 个周期（约相当于 60 岁起始队列的终生）。
- **策略：** *常规诊疗* vs. *每年一次 LDCT 筛查*（处于健康状态者每年接受筛查，考虑依从性与假阳性随访）。
- **筛查效应：** 分期偏移（stage shift）——检出肺癌中局限期比例由 22% 提高到 62%，并按依从性加权。
- **筛查危害与成本：** 每轮筛查假阳性概率 10%，计入假阳性随访成本与一个周期的效用损失。
- **贴现：** 成本与 QALY 均按 3%/年贴现；**半周期校正：** 采用梯形法（周期初与周期末状态分布取平均）。

### 参数

所有参数均为**示例性取值**，参照肺癌筛查与卫生经济学文献中报道的范围选取，用于演示建模流程，**未针对任何特定卫生体系进行校准**。

| 参数 | 基础值 | PSA 分布 | 单因素敏感性范围 |
|---|---:|---|---|
| 肺癌年发病率 | 0.6% / 年 | Beta（均值 0.006，SD 0.001） | 0.3%–0.9% |
| 常规诊疗局限期比例 | 22% | Beta（0.22，SD 0.05） | 15%–30% |
| 筛查检出局限期比例 | 62% | Beta（0.62，SD 0.06） | 52%–72% |
| 局限期 → 晚期进展概率 | 15% / 年 | Beta（0.15，SD 0.03） | 8%–22% |
| 局限期年病死率 | 7% / 年 | Beta（0.07，SD 0.02） | 4%–10% |
| 晚期年病死率 | 35% / 年 | Beta（0.35，SD 0.05） | 25%–45% |
| 其他原因死亡率 | 1.5% / 年 | Beta（0.015，SD 0.004） | 0.8%–2.2% |
| 筛查依从性 | 90% | Beta（0.90，SD 0.03） | 70%–100% |
| 每轮筛查假阳性率 | 10% | Beta（0.10，SD 0.025） | 5%–15% |
| 成本：LDCT 筛查 | $200 | Gamma（均值 200，SD 40） | $100–$350 |
| 成本：假阳性随访 | $500 | Gamma（500，150） | $250–$800 |
| 成本：局限期肺癌（每年） | $25,000 | Gamma（25,000，5,000） | $15,000–$35,000 |
| 成本：晚期肺癌（每年） | $45,000 | Gamma（45,000，9,000） | $30,000–$60,000 |
| 效用：健康 | 0.86 | Beta（0.86，SD 0.03） | 0.80–0.90 |
| 效用：局限期 | 0.70 | Beta（0.70，SD 0.05） | 0.60–0.80 |
| 效用：晚期 | 0.50 | Beta（0.50，SD 0.08） | 0.40–0.60 |
| 假阳性效用损失（一个周期） | 0.005 | Beta（0.005，SD 0.0015） | 0.002–0.010 |
| 贴现率 | 3% / 年 | 固定 | 0%–5% |

### 结果

#### 基础案例分析（确定性模型，WTP = $100,000/QALY）

| 策略 | 贴现成本（美元） | 贴现 QALY | 增量成本 | 增量 QALY | ICER（美元/QALY） | 增量 NMB |
|---|---:|---:|---:|---:|---:|---:|
| 常规诊疗 | 10,362 | 12.5014 | — | — | — | — |
| 每年 LDCT 筛查 | 14,636 | 12.5533 | 4,274 | 0.0519 | **82,366** | **+915** |

在基础假设下，每年 LDCT 筛查每人多花 **$4,274**、多获得 **0.0519 个 QALY**，即 **ICER 约为 $82,400/QALY**。在 $100,000/QALY 的支付意愿阈值下，增量净货币收益为 **每人 +$915**。

#### 概率敏感性分析（2,000 次模拟）

| 指标 | 估计值 |
|---|---:|
| 增量成本均值（95% 区间） | $4,276（$2,380 – $6,623） |
| 增量 QALY 均值（95% 区间） | 0.0526（0.0195 – 0.0959） |
| $100,000/QALY 下的增量 NMB 均值 | $985 |
| $50,000/QALY 下具有成本效果的概率 | 7.1% |
| $100,000/QALY 下具有成本效果的概率 | 69.8% |
| $150,000/QALY 下具有成本效果的概率 | 92.6% |
| $100,000/QALY 下的 EVPI（每人） | $301 |

![成本效果平面](outputs/figures/fig2_ce_plane.png)

![CEAC 与 EVPI](outputs/figures/fig3_ceac_evpi.png)

#### 单因素敏感性分析

龙卷风图按各参数对增量 NMB（$100,000/QALY）的影响程度排序。主要驱动因素为：**肺癌发病率**、**LDCT 筛查成本**、**筛查下的局限期比例**、**局限期进展概率**，以及**局限期肺癌的成本与效用**。

![龙卷风图](outputs/figures/fig4_tornado.png)

#### Markov 队列轨迹

![Markov 轨迹](outputs/figures/fig1_markov_trace.png)

### 复现方法

```bash
git clone https://github.com/renguangxi202-glitch/ldct-lung-screening-cea.git
cd ldct-lung-screening-cea
Rscript R/run_all.R         # 约 5 秒：生成 outputs/tables/*.csv 与 outputs/figures/*.png
Rscript tests/check_model.R # 13 项模型合理性检查
```

环境要求：R ≥ 4.1，以及 `ggplot2`、`dplyr`、`tidyr`、`patchwork`、`scales` 包。
PSA 已固定随机种子（`set.seed(20261218)`），所有数字可完全复现。

### 目录结构

```
ldct-lung-screening-cea/
├── R/
│   ├── 01_parameters.R      # 基础参数、PSA 分布、敏感性范围、绘图主题
│   ├── 02_markov_model.R    # 转移矩阵、状态收益、队列模型、成本效果汇总
│   ├── 03_deterministic.R   # 基础案例 + 单因素敏感性分析
│   ├── 04_psa.R             # 2,000 次 PSA 模拟、CEAC、EVPI
│   ├── 05_figures.R         # 4 张发表级图表
│   └── run_all.R            # 一条命令跑通全流程
├── data/                    # （预留：用户自定义参数集）
├── outputs/
│   ├── figures/             # fig1–fig4（PNG，220 dpi）
│   └── tables/              # 基础案例、Markov 轨迹、PSA、CEAC/EVPI、龙卷风数据
├── tests/
│   └── check_model.R        # 轻量模型合理性检查
└── README.md
```

### 局限性

- 参数为示例性取值，未针对试验数据进行校准或验证，结果不可用于临床或政策决策。
- 其他原因死亡率设为常数；规范分析应使用分年龄、分性别的寿命表。
- 筛查收益用简化的分期偏移表示，未显式建模灵敏度、特异度、过度诊断与领先时间偏倚。
- 成本为按状态计算的年均成本，未纳入一次性诊断/分期费用及生产力损失。
- 采用卫生体系视角，不含社会成本、公平性与预算影响分析。

### 相关开源项目

- [hesim-dev/hesim](https://github.com/hesim-dev/hesim) — R 语言卫生经济学模拟建模与决策分析
- [giabaio/survHE](https://github.com/giabaio/survHE) — 卫生经济学评价中的生存分析
- [hesim-dev/rcea](https://github.com/hesim-dev/rcea) — R 语言成本效果分析课程材料
- [Excel-R-tutorials/Markov-model-introduction](https://github.com/Excel-R-tutorials/Markov-model-introduction) — Markov 模型卫生经济学入门
- [Health-Economics-in-R/CEdecisiontree](https://github.com/Health-Economics-in-R/CEdecisiontree) — 决策树成本效果分析
- [n8thangreen/health_economics_R_packages](https://github.com/n8thangreen/health_economics_R_packages) — 卫生经济学 R 包清单
- [tristansnowsill/R-ENaBL](https://github.com/tristansnowsill/R-ENaBL) — 肺癌筛查自然史卫生经济模型的 R 实现

### 参考文献

- National Lung Screening Trial Research Team. Reduced lung-cancer mortality with low-dose computed tomographic screening. *N Engl J Med*. 2011;365:395–409. doi:10.1056/NEJMoa1102873
- de Koning HJ, et al. Reduced lung-cancer mortality with volume CT screening in a randomized trial (NELSON). *N Engl J Med*. 2020;382:503–513. doi:10.1056/NEJMoa1911793
- US Preventive Services Task Force. Screening for Lung Cancer: US Preventive Services Task Force Recommendation Statement. *JAMA*. 2021;325(10):962–970. doi:10.1001/jama.2021.1117
- Briggs A, Claxton K, Sculpher M. *Decision Modelling for Health Economic Evaluation*. Oxford University Press; 2006.
- Drummond MF, et al. *Methods for the Economic Evaluation of Health Care Programmes*. 4th ed. Oxford University Press; 2015.

---

*This is an illustrative modelling exercise, not medical advice. 本项目为建模练习，不构成医学建议。*