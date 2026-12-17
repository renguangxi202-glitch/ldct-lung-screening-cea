# Cost-Effectiveness of Annual LDCT Lung Cancer Screening in R

**A reproducible Markov cohort model with deterministic analysis, probabilistic sensitivity analysis (PSA), CEAC, EVPI/EVPPI, two-way sensitivity, break-even pricing, scenario analysis and budget impact analysis — plus publication-ready figures.**

[English](#english) | [中文](#中文)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
![Model](https://img.shields.io/badge/model-Markov%20cohort-1b3a5c)
![PSA](https://img.shields.io/badge/PSA-2%2C000%20simulations-2a9d8f)
![VOI](https://img.shields.io/badge/VOI-EVPI%20%2B%20EVPPI-e9c46a)
![BIA](https://img.shields.io/badge/BIA-5--year%20budget%20impact-e76f51)
[![Reproduce analysis](https://github.com/renguangxi202-glitch/ldct-lung-screening-cea/actions/workflows/reproduce.yml/badge.svg)](https://github.com/renguangxi202-glitch/ldct-lung-screening-cea/actions/workflows/reproduce.yml)

---

## English

### Overview

This repository implements a **4-state Markov cohort model in R** to evaluate the cost-effectiveness of **annual low-dose CT (LDCT) screening vs. usual care** for lung cancer among high-risk adults (e.g. older adults with a heavy smoking history).

It walks through the full workflow of a health economic evaluation:

1. **Model construction** — transition matrix, state rewards, half-cycle correction and discounting;
2. **Base-case analysis** — discounted costs, QALYs, incremental cost-effectiveness ratio (ICER) and net monetary benefit (NMB);
3. **One-way sensitivity analysis** — tornado diagram of the key drivers;
4. **Probabilistic sensitivity analysis (PSA)** — 2,000 Monte Carlo simulations with beta/gamma distributions;
5. **Decision uncertainty** — cost-effectiveness plane, cost-effectiveness acceptability curves (CEAC) and expected value of perfect information (EVPI);
6. **Value of information (v2)** — population EVPI and GAM-based EVPPI for individual parameters and parameter groups;
7. **Deterministic extensions (v2)** — two-way sensitivity, break-even LDCT pricing and joint scenario analysis;
8. **Budget impact analysis (v2)** — 5-year net budget impact with uptake ramp, component decomposition and probabilistic interval.

### Why this project

Most introductory health-economics R repositories focus on toy Markov examples without PSA, CEAC or EVPI, while full lung-cancer screening health economic models (e.g. `R-ENaBL`) are large research codebases. This project sits in between: a **compact, fully commented, one-command reproducible template** that is specific to LDCT lung-cancer screening, and that is easy to read, adapt and extend.

The v2 extension adds the questions a decision-maker asks after the base case: *what is uncertain, what is information worth, at what price does the decision flip, and what does rollout cost?* See [METHODS.md](METHODS.md) for the formulas and modelling assumptions, and [DECISION_BRIEF.md](DECISION_BRIEF.md) for a one-page summary.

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

#### Value of information (v2)

At WTP $100,000/QALY, resolving **all** decision uncertainty is worth **$301 per eligible person**; over a 5-year decision horizon with 100,000 eligible adults per year (3% discount), the **population EVPI is $142.0 million**.

| VOI metric (WTP = $100,000/QALY) | Per person | Population (5 years) |
|---|---:|---:|
| **EVPI — all parameters** | **$301** | **$142.0M** |
| EVPPI — natural history (7 parameters) | $184 (61%) | $86.8M |
| EVPPI — costs (4 parameters) | $66 (22%) | $31.3M |
| EVPPI — utilities (4 parameters) | $27 (9%) | $12.9M |
| EVPPI — screening performance (2 parameters) | $0.2 (<1%) | $0.1M |

The top single-parameter EVPPIs are **lung-cancer incidence** ($39/person), **localised share under screening** ($32), **localised cancer cost** ($18), **localised utility** ($17) and **LDCT screen cost** ($11). EVPPI is estimated with a GAM regression metamodel over the 2,000 PSA draws (with a bin-mean cross-check in `outputs/tables/evppi_single.csv`); individual EVPPIs are not additive. Natural-history uncertainty alone accounts for 61% of EVPI, so research on incidence, stage shift, progression and localised-disease costs has the highest expected value.

![EVPPI](outputs/figures/fig5_evppi.png)

#### Two-way sensitivity and break-even price (v2)

Across 806 combinations of annual incidence (0.3%–0.9%) and LDCT price ($100–$350), annual LDCT has positive incremental NMB at $100,000/QALY in **61.9%** of combinations. The cost-effectiveness boundary passes through roughly **0.33% incidence at $100**, **0.49% at $200** and **0.73% at $350** per screen.

| WTP threshold | Break-even LDCT price | Headroom vs $200 base price |
|---:|---:|---:|
| $50,000/QALY | $70.13 | −$129.87 (−65%) |
| $100,000/QALY | $270.76 | **+$70.76 (+35%)** |
| $150,000/QALY | $471.38 | +$271.38 (+136%) |

At the base WTP, the screening price could rise about 35% before the base-case decision flips from cost-effective to not cost-effective.

![Two-way sensitivity](outputs/figures/fig6_two_way.png)

#### Budget impact analysis (v2)

Illustrative rollout: 100,000 eligible adults, 5-year undiscounted horizon, uptake ramp 10% → 25% → 40% → 50% → 50%.

| Metric | Value |
|---|---:|
| 5-year net budget impact | **$32.5M** |
| — screening + false-positive work-up | $36.9M |
| — cancer-care offset | −$4.4M |
| Peak annual net budget impact | $10.1M (year 5) |
| PSA 5-year net impact (mean, 95% interval) | $32.3M ($12.6M – $52.0M) |
| P(5-year net budget impact > 0) | 99.8% |

![Budget impact](outputs/figures/fig7_budget_impact.png)

#### Scenario analysis (v2)

| Scenario | Incremental cost | Incremental QALYs | ICER (USD/QALY) | Incremental NMB at $100k |
|---|---:|---:|---:|---:|
| Base case | $4,274 | 0.0519 | $82,366 | **+$915** |
| Low adherence (70%) | $3,324 | 0.0404 | $82,366 | +$712 |
| High LDCT cost ($350) | $6,214 | 0.0519 | $119,749 | −$1,025 |
| Lower stage shift (52%) | $4,014 | 0.0373 | $107,604 | −$284 |
| Conservative bundle | $4,458 | 0.0123 | $363,662 | −$3,232 |
| Optimistic bundle | $4,221 | 0.1117 | $37,789 | +$6,949 |

![Scenario analysis](outputs/figures/fig8_scenarios.png)

#### Markov trace

![Markov trace](outputs/figures/fig1_markov_trace.png)

### Reproducing the results

```bash
git clone https://github.com/renguangxi202-glitch/ldct-lung-screening-cea.git
cd ldct-lung-screening-cea
Rscript R/run_all.R         # ~19 seconds: writes outputs/tables/*.csv and outputs/figures/*.png
Rscript tests/check_model.R # 24 sanity checks on the model and extended modules
```

Requirements: R ≥ 4.1 and the packages `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `scales`, `mgcv`.
The PSA is seeded (`set.seed(20261218)`) so all numbers are exactly reproducible. The full
formulas, assumptions and verification list are in [METHODS.md](METHODS.md); a one-page
summary is in [DECISION_BRIEF.md](DECISION_BRIEF.md).

### Repository structure

```
ldct-lung-screening-cea/
├── R/
│   ├── 01_parameters.R      # base-case values, PSA distributions, sensitivity ranges, VOI/BIA settings, theme
│   ├── 02_markov_model.R    # transition matrix, state rewards, cohort model, CE summary
│   ├── 03_deterministic.R   # base case + one-way sensitivity analysis
│   ├── 04_psa.R             # 2,000 PSA simulations, CEAC, EVPI, stores psa_draws.csv
│   ├── 05_voi.R             # population EVPI, GAM-based single-parameter and group EVPPI
│   ├── 06_two_way.R         # two-way sensitivity grid, break-even LDCT price, scenario analysis
│   ├── 07_budget_impact.R   # 5-year budget impact with uptake ramp and PSA interval
│   ├── 08_figures.R         # publication-ready figures 1–8
│   └── run_all.R            # one-command pipeline
├── data/                    # (reserved for user-supplied parameter sets)
├── outputs/
│   ├── figures/             # fig1–fig8 (PNG, 220 dpi)
│   └── tables/              # base case, Markov trace, PSA, CEAC/EVPI, one-way, EVPPI, EVPI,
│                            # two-way, threshold, scenario and BIA tables
├── tests/
│   └── check_model.R        # 24 sanity checks (core model + extended modules)
├── METHODS.md               # methods note: formulas, assumptions, limitations
├── DECISION_BRIEF.md        # one-page decision summary
└── README.md
```

### Limitations

- Parameters are illustrative and have not been calibrated or validated against trial data; results should not be used for clinical or policy decisions.
- Other-cause mortality is constant over time; a real analysis would use age- and sex-specific life tables.
- Screening benefit is represented by a simplified stage shift; sensitivity, specificity, overdiagnosis and lead-time bias are not modelled explicitly.
- Costs are state-based annual averages and do not include one-off diagnostic/staging costs or productivity losses.
- The core analysis takes a health-system perspective; societal costs and equity are out of scope.
- VOI estimates rely on GAM regression metamodels; individual EVPPIs are not additive and EVSI is not computed. Population EVPI assumes an illustrative fixed annual eligible population and a 5-year value horizon.
- The BIA module is a transparent component-based, undiscounted calculation with a fixed illustrative uptake ramp; it omits implementation costs, price negotiation and multi-year population dynamics.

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
- Strong M, Oakley JE, Brennan A, Breeze P. Estimating multiparameter partial expected value of perfect information from a probabilistic sensitivity analysis sample: a nonparametric regression approach. *Med Decis Making*. 2014;34(3):311–326.
- Brennan A, Kharroubi S, O'Hagan A, Chilcott J. Calculating partial expected value of perfect information via Monte Carlo sampling algorithms. *Med Decis Making*. 2007;27(4):448–470.
- Sullivan SD, et al. Budget impact analysis—principles of good practice: report of the ISPOR 2012 Budget Impact Analysis Good Practice II Task Force. *Value Health*. 2014;17(1):5–14.

---

## 中文

### 项目简介

本仓库用 **R 语言实现了一个 4 状态 Markov 队列模型**，用于评价高危人群（如长期重度吸烟的中老年人）中**每年一次低剂量 CT（LDCT）筛查 vs. 常规诊疗**的肺癌筛查成本效果。

项目完整覆盖了卫生经济学评价的标准流程：

1. **模型构建** — 转移概率矩阵、状态成本/效用、半周期校正与贴现；
2. **基础案例分析** — 贴现成本、QALY、增量成本效果比（ICER）与净货币收益（NMB）；
3. **单因素敏感性分析** — 龙卷风图展示关键驱动因素；
4. **概率敏感性分析（PSA）** — 2,000 次蒙特卡洛模拟，采用 Beta / Gamma 分布刻画不确定性；
5. **决策不确定性** — 成本效果平面、成本效果可接受曲线（CEAC）与完美信息期望价值（EVPI）；
6. **信息价值（v2）** — 人群 EVPI，以及基于 GAM 回归元模型的单参数与分组 EVPPI；
7. **确定性扩展（v2）** — 二维敏感性分析、LDCT 盈亏平衡价格与联合情景分析；
8. **预算影响分析（v2）** — 5 年净预算影响、成本构成拆解、PSA 不确定性区间。

### 为什么做这个项目

现有 GitHub 上的卫生经济学 R 仓库大多停留在“玩具级”Markov 示例，没有 PSA、CEAC 或 EVPI；而完整的肺癌筛查卫生经济模型（如 `R-ENaBL`）又是庞大的研究级代码。本项目定位在两者之间：**一个专门面向 LDCT 肺癌筛查、结构紧凑、注释完整、一条命令即可复现的模板**，方便阅读、改写和扩展。

v2 进一步补齐了决策者在基础案例之后最关心的问题：*不确定性在哪里、信息值多少钱、价格涨到多少决策会翻转、实际铺开要花多少预算？* 公式与假设见 [METHODS.md](METHODS.md)，一页纸结论见 [DECISION_BRIEF.md](DECISION_BRIEF.md)。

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

#### 信息价值（v2）

在 $100,000/QALY 的支付意愿下，消除**全部**决策不确定性价值 **$301/人**；若每年有 100,000 名符合条件成人、决策价值覆盖 5 年、按 3% 贴现，**人群 EVPI 为 $142.0M（约 1.42 亿美元）**。

| VOI 指标（WTP = $100,000/QALY） | 每人 | 人群（5 年） |
|---|---:|---:|
| **EVPI — 全部参数** | **$301** | **$142.0M** |
| EVPPI — 自然史（7 个参数） | $184（61%） | $86.8M |
| EVPPI — 成本（4 个参数） | $66（22%） | $31.3M |
| EVPPI — 效用（4 个参数） | $27（9%） | $12.9M |
| EVPPI — 筛查性能（2 个参数） | $0.2（<1%） | $0.1M |

单参数 EVPPI 最高的是：**肺癌发病率**（$39/人）、**筛查下的局限期比例**（$32）、**局限期肺癌成本**（$18）、**局限期效用**（$17）和 **LDCT 筛查成本**（$11）。EVPPI 使用 2,000 次 PSA 抽样上的 GAM 回归元模型估计（`evppi_single.csv` 同时提供 20 组分箱均值法作为交叉验证）；单参数 EVPPI 不可直接相加。自然史不确定性贡献了 EVPI 的 61%，说明针对发病率、分期偏移、进展与局限期成本的进一步研究信息价值最高。

![EVPPI](outputs/figures/fig5_evppi.png)

#### 二维敏感性与盈亏平衡价格（v2）

在年发病率 0.3%–0.9%、LDCT 价格 $100–$350 的 806 个组合中，按 $100,000/QALY，LDCT 筛查在 **61.9%** 的组合中具有正的增量 NMB。成本效果边界大致经过：**LDCT $100 时发病率约 0.33%**、**$200 时约 0.49%**、**$350 时约 0.73%**。

| 支付意愿阈值 | LDCT 盈亏平衡价格 | 相对 $200 基础价格的空间 |
|---:|---:|---:|
| $50,000/QALY | $70.13 | −$129.87（−65%） |
| $100,000/QALY | $270.76 | **+$70.76（+35%）** |
| $150,000/QALY | $471.38 | +$271.38（+136%） |

在基础 WTP 下，LDCT 单次价格还可上涨约 35%，才会使基础案例从“具有成本效果”翻转为“不具有成本效果”。

![二维敏感性分析](outputs/figures/fig6_two_way.png)

#### 预算影响分析（v2）

示例性推广情景：100,000 名符合条件成人，5 年未贴现，年度采纳率 10% → 25% → 40% → 50% → 50%。

| 指标 | 数值 |
|---|---:|
| 5 年净预算影响 | **$32.5M** |
| — 筛查 + 假阳性随访 | $36.9M |
| — 肺癌治疗费用抵扣（offset） | −$4.4M |
| 年度净预算影响峰值 | $10.1M（第 5 年） |
| PSA 5 年净影响（均值，95% 区间） | $32.3M（$12.6M – $52.0M） |
| 5 年净预算影响 > 0 的概率 | 99.8% |

![预算影响分析](outputs/figures/fig7_budget_impact.png)

#### 情景分析（v2）

| 情景 | 增量成本 | 增量 QALY | ICER（美元/QALY） | $100,000/QALY 下的增量 NMB |
|---|---:|---:|---:|---:|
| 基础案例 | $4,274 | 0.0519 | $82,366 | **+$915** |
| 低依从性（70%） | $3,324 | 0.0404 | $82,366 | +$712 |
| 高 LDCT 价格（$350） | $6,214 | 0.0519 | $119,749 | −$1,025 |
| 较低分期偏移（52%） | $4,014 | 0.0373 | $107,604 | −$284 |
| 保守组合 | $4,458 | 0.0123 | $363,662 | −$3,232 |
| 乐观组合 | $4,221 | 0.1117 | $37,789 | +$6,949 |

![情景分析](outputs/figures/fig8_scenarios.png)

#### Markov 队列轨迹

![Markov 轨迹](outputs/figures/fig1_markov_trace.png)

### 复现方法

```bash
git clone https://github.com/renguangxi202-glitch/ldct-lung-screening-cea.git
cd ldct-lung-screening-cea
Rscript R/run_all.R         # 约 19 秒：生成 outputs/tables/*.csv 与 outputs/figures/*.png
Rscript tests/check_model.R # 24 项模型与扩展模块合理性检查
```

环境要求：R ≥ 4.1，以及 `ggplot2`、`dplyr`、`tidyr`、`patchwork`、`scales`、`mgcv` 包。
PSA 已固定随机种子（`set.seed(20261218)`），所有数字可完全复现。公式、假设与校验清单见
[METHODS.md](METHODS.md)，一页纸结论见 [DECISION_BRIEF.md](DECISION_BRIEF.md)。

### 目录结构

```
ldct-lung-screening-cea/
├── R/
│   ├── 01_parameters.R      # 基础参数、PSA 分布、敏感性范围、VOI/BIA 设置、绘图主题
│   ├── 02_markov_model.R    # 转移矩阵、状态收益、队列模型、成本效果汇总
│   ├── 03_deterministic.R   # 基础案例 + 单因素敏感性分析
│   ├── 04_psa.R             # 2,000 次 PSA 模拟、CEAC、EVPI，保存 psa_draws.csv
│   ├── 05_voi.R             # 人群 EVPI、GAM 单参数与分组 EVPPI
│   ├── 06_two_way.R         # 二维敏感性网格、LDCT 盈亏平衡价格、情景分析
│   ├── 07_budget_impact.R   # 5 年预算影响（含采纳率爬坡与 PSA 区间）
│   ├── 08_figures.R         # 发表级图表 1–8
│   └── run_all.R            # 一条命令跑通全流程
├── data/                    # （预留：用户自定义参数集）
├── outputs/
│   ├── figures/             # fig1–fig8（PNG，220 dpi）
│   └── tables/              # 基础案例、Markov 轨迹、PSA、CEAC/EVPI、单因素、
│                            # EVPPI、EVPI、二维、阈值、情景与 BIA 表
├── tests/
│   └── check_model.R        # 24 项合理性检查（核心模型 + 扩展模块）
├── METHODS.md               # 方法说明：公式、假设与局限
├── DECISION_BRIEF.md        # 一页纸决策摘要
└── README.md
```

### 局限性

- 参数为示例性取值，未针对试验数据进行校准或验证，结果不可用于临床或政策决策。
- 其他原因死亡率设为常数；规范分析应使用分年龄、分性别的寿命表。
- 筛查收益用简化的分期偏移表示，未显式建模灵敏度、特异度、过度诊断与领先时间偏倚。
- 成本为按状态计算的年均成本，未纳入一次性诊断/分期费用及生产力损失。
- 核心分析采用卫生体系视角；社会成本与公平性不在范围内。
- VOI 估计依赖 GAM 回归元模型；单参数 EVPPI 不可相加，且未计算 EVSI。人群 EVPI 假设每年符合条件人群固定为示例值、价值期限 5 年。
- 预算影响模块是透明但简化的分项、未贴现计算，采纳率爬坡固定，未纳入实施成本、价格谈判与多年人群动态。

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
- Strong M, Oakley JE, Brennan A, Breeze P. Estimating multiparameter partial expected value of perfect information from a probabilistic sensitivity analysis sample: a nonparametric regression approach. *Med Decis Making*. 2014;34(3):311–326.
- Brennan A, Kharroubi S, O'Hagan A, Chilcott J. Calculating partial expected value of perfect information via Monte Carlo sampling algorithms. *Med Decis Making*. 2007;27(4):448–470.
- Sullivan SD, et al. Budget impact analysis—principles of good practice: report of the ISPOR 2012 Budget Impact Analysis Good Practice II Task Force. *Value Health*. 2014;17(1):5–14.

---

*This is an illustrative modelling exercise, not medical advice. 本项目为建模练习，不构成医学建议。*