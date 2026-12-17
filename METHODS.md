# Methods Note — Decision-Analytic Extensions (v2)

This note documents the methods behind the extended analyses in this repository:
value of information (VOI), two-way sensitivity and break-even analysis, joint
scenario analysis, and budget impact analysis (BIA). It is written to make every
number in the README traceable to an explicit assumption and a line of code.

All parameters remain **illustrative** and are not calibrated to a specific
health system. The model is a methodological template, not a policy recommendation.

---

## 1. Reproducibility contract

- **One command:** `Rscript R/run_all.R` regenerates all tables and figures from scratch.
- **Seed:** PSA draws use `set.seed(20261218)` in `R/04_psa.R` (2,000 simulations).
- **Deterministic checks:** `Rscript tests/check_model.R` runs 24 sanity checks (model probabilities,
  cohort occupancy, identity of ICER/NMB, EVPPI bounds, budget-impact identities, etc.).
- **Inputs:** all model parameters live in `R/01_parameters.R`; the extended decision context
  (`voi_settings`, `bia_settings`) is also defined there and is explicitly illustrative.
- **Outputs:** every table is written to `outputs/tables/*.csv`; every figure to
  `outputs/figures/*.png`.

---

## 2. Markov cohort model

Four health states: **Well**, **Localized**, **Advanced**, **Dead**. Cycle length is
1 year, horizon 25 years, cohort starts in **Well**.

For strategy $s \in \{\text{usual care}, \text{LDCT screening}\}$, the annual transition
matrix $P_s$ has rows summing to 1:

- Well → Localized / Advanced: annual incidence $p_{\text{inc}}$ split by the strategy-specific
  localized share $q_s$; Well → Dead: other-cause mortality.
- Localized → Advanced: progression probability; Localized → Dead: competing risk of
  lung-cancer case fatality and other-cause mortality.
- Advanced → Dead: competing risk of advanced case fatality and other-cause mortality.
- Dead is absorbing.

The screening strategy changes the localized share among detected cancers:

$$q_{\text{screen}} = a \cdot q_{\text{screen-detected}} + (1-a) \cdot q_{\text{usual}},$$

where $a$ is adherence. Annual screening cost and false-positive work-up cost are applied
to the Well state as $a c_{\text{LDCT}} + a \cdot f c_{\text{workup}}$; a one-cycle
disutility is applied for false positives.

State occupancy $\pi_t$ evolves as $\pi_t = \pi_{t-1} P_s$ with $\pi_0 = (1,0,0,0)$.
With half-cycle correction (trapezoidal rule), cycle-$t$ occupancy is
$\bar\pi_t = (\pi_{t-1}+\pi_t)/2$. Discounted totals use $r = 3\%$:

$$C_s = \sum_{t=1}^{25} \frac{\bar\pi_t \cdot c_s}{(1+r)^{t-1}}, \qquad
Q_s = \sum_{t=1}^{25} \frac{\bar\pi_t \cdot u_s}{(1+r)^{t-1}}.$$

Incremental values are $\Delta C = C_{\text{screen}} - C_{\text{usual}}$,
$\Delta Q = Q_{\text{screen}} - Q_{\text{usual}}$, and
$\text{ICER} = \Delta C / \Delta Q$.
At willingness-to-pay $\lambda = \$100{,}000$/QALY, incremental net monetary benefit is
$\text{INMB} = \lambda \Delta Q - \Delta C$.

---

## 3. Probabilistic sensitivity analysis (PSA)

Seventeen parameters are sampled independently from Beta (probabilities and utilities)
or Gamma (costs) distributions matched to the base-case mean and SD by method of moments.
Two thousand draws are used. For each draw the model is run for both strategies:

- Cost-effectiveness acceptability curve (CEAC): fraction of draws with
  $\lambda \Delta Q - \Delta C > 0$.
- Per-person EVPI: $\mathbb{E}[\max(\text{INMB},0)] - \max(\mathbb{E}[\text{INMB}],0)$
  (equivalent to the expected value of choosing the better strategy with perfect information).

---

## 4. Value of information (VOI)

### 4.1 Population EVPI

The decision is assumed to affect `eligible_per_year = 100,000` adults each year for
5 years; future value is discounted at 3%/yr. The discounted annuity factor is

$$A = \sum_{t=0}^{4} \frac{1}{(1.03)^t} = 4.7171,$$

so population EVPI = per-person EVPI × 100,000 × 4.7171. This is an illustrative
decision context, not an epidemiological estimate of the eligible US population.

### 4.2 EVPPI by parameter and parameter group

For a parameter (or group of parameters) $\theta_I$, the expected value of partial
perfect information is

$$\text{EVPPI}_I = \mathbb{E}_{\theta_I}\!\left[\max\{\mathbb{E}[\text{INMB}\mid\theta_I],0\}\right]
- \max\{\mathbb{E}[\text{INMB}],0\}.$$

Because the inner conditional expectation cannot be computed directly from 2,000 PSA
draws without a metamodel, we use the regression-based approach (Strong et al., 2014):

- **Single parameter:** fit a penalized spline GAM
  $\text{INMB} \sim s(\theta_i)$ with REML smoothing (`mgcv::gam`); use fitted values
  $\hat g(\theta_i)$ as estimates of $\mathbb{E}[\text{INMB}\mid\theta_i]$.
- **Parameter groups:** fit an additive GAM over the group's parameters
  (`Natural history`, `Screening performance`, `Costs`, `Utilities`) with one smooth
  term per parameter; use fitted values as conditional expectations.
- **Cross-check:** a 20-bin non-parametric bin-mean estimate is also written to
  `evppi_single.csv` (`evppi_per_person_bins`). The two approaches are noisy in
  different ways; the main results use the GAM metamodel.

Interpretation notes:

- EVPPI is the value of information that could **change the decision**, not the value of
  reducing variance in INMB; parameters can have large one-way influence yet zero EVPPI
  if uncertainty in them never flips the optimal strategy once other uncertainty is
  averaged over.
- Individual EVPPIs are **not additive**; sum of single-parameter EVPPIs can exceed EVPI.
- GAM metamodels approximate conditional expectations; results should be read as
  indicative rankings and magnitudes, not exact analytical values.

---

## 5. Two-way sensitivity, break-even price, and scenarios

- **Two-way grid:** annual incidence 0.3%–0.9% (31 values) × LDCT price \$100–\$350 in
  \$10 steps (26 values) = 806 combinations; all other parameters at base case. The
  reported cell value is incremental NMB at \$100,000/QALY; the NMB = 0 contour separates
  cost-effective from non-cost-effective combinations.
- **Break-even LDCT price:** solve for $c_{\text{LDCT}}$ such that
  $\text{INMB}(c_{\text{LDCT}}) = 0$ using `uniroot` over \$0–\$5,000, at WTP \$50k,
  \$100k and \$150k.
- **Scenarios:** joint deterministic changes, including single-lever scenarios
  (adherence 70%, LDCT \$350, screening localized share 52%) and two multi-lever bundles
  (conservative and optimistic). Bundles are stress tests, not formal policy options.

---

## 6. Budget impact analysis (BIA)

The BIA is a 5-year, undiscounted, health-system-payer calculation for an illustrative
eligible population of 100,000 adults with annual uptake ramp
$u_t = (10\%, 25\%, 40\%, 50\%, 50\%)$.

Let $\bar\pi^{s}_t$ be the half-cycle-corrected occupancy in cycle $t$ for strategy $s$.
Annual per-person cost components are

$$\text{screening\&workup}_{s,t} = \bar\pi^{s}_{t,\text{Well}} \cdot
  \left(a c_{\text{LDCT}} + a f c_{\text{workup}}\right),$$

$$\text{cancer}_{s,t} = \bar\pi^{s}_{t,\text{Localized}} c_{\text{local}} +
  \bar\pi^{s}_{t,\text{Advanced}} c_{\text{adv}}.$$

The annual net budget impact is

$$\text{BI}_t = N \cdot u_t \cdot \left[
  \left(\text{screening\&workup}_{\text{screen},t} + \text{cancer}_{\text{screen},t}\right)
  - \left(\text{screening\&workup}_{\text{usual},t} + \text{cancer}_{\text{usual},t}\right)
\right].$$

The decomposition reports screening/work-up costs separately from the cancer-care offset
(negative when downstaging reduces cancer care costs). Uncertainty is obtained by applying
the same uptake ramp to each of the 2,000 PSA parameter draws. This is a transparent
component-based BIA, not a full ISPOR Good Practice II costing study.

---

## 7. Verification

`tests/check_model.R` verifies both the core model and the extended modules, including:

1. transition rows sum to 1 and probabilities lie in [0,1] for both strategies;
2. cohort occupancy sums to 1 in every cycle;
3. base-case ICER and NMB identities;
4. PSA probabilities in [0,1];
5. `psa_draws.csv` has 2,000 rows and all 17 parameters;
6. single-parameter and group EVPPI are non-negative and do not exceed total EVPI;
7. population EVPI equals per-person EVPI × multiplier;
8. break-even LDCT price makes INMB zero at the base WTP;
9. two-way grid contains the base-case point and finite NMBs;
10. base-case scenario reproduces the deterministic ICER;
11. budget-impact components sum to net budget impact and cumulative equals `cumsum`;
12. PSA budget-impact interval is ordered and 5-year mean matches the final cumulative mean.

The full pipeline takes about 19 seconds on a standard laptop (R 4.6.0) and has no
external data dependency beyond the installed R packages (`ggplot2`, `dplyr`, `tidyr`,
`patchwork`, `scales`, `mgcv`).

---

## 8. Limitations

- **Illustrative parameters:** not calibrated to any specific country, payer or trial; do
  not use for policy or clinical decisions.
- **Model structure:** 4-state cohort, constant other-cause mortality, simplified stage
  shift; does not explicitly model sensitivity/specificity, overdiagnosis, lead time,
  age/sex life tables, or screening stop age.
- **VOI approximations:** GAM metamodel for EVPPI; no EVSI or research-cost optimisation.
  Population EVPI assumes a fixed annual eligible population and 5-year value horizon.
- **BIA:** undiscounted, fixed uptake ramp, no price negotiation or implementation costs;
  population and uptake are illustrative.
- **Uncertainty scope:** PSA varies 17 parameters independently; structural uncertainty
  and correlation between parameters are not represented.

---

## 9. References

- Briggs A, Claxton K, Sculpher M. *Decision Modelling for Health Economic Evaluation.*
  Oxford University Press; 2006.
- Drummond MF, Sculpher MJ, Claxton K, Stoddart GL, Torrance GW. *Methods for the
  Economic Evaluation of Health Care Programmes.* 4th ed. Oxford University Press; 2015.
- Strong M, Oakley JE, Brennan A, Breeze P. Estimating multiparameter partial expected
  value of perfect information from a probabilistic sensitivity analysis sample: a
  nonparametric regression approach. *Med Decis Making.* 2014;34(3):311–326.
- Brennan A, Kharroubi S, O'Hagan A, Chilcott J. Calculating partial expected value of
  perfect information via Monte Carlo sampling algorithms. *Med Decis Making.*
  2007;27(4):448–470.
- Sullivan SD, Mauskopf JA, Augustovski F, et al. Budget impact analysis—principles of
  good practice: report of the ISPOR 2012 Budget Impact Analysis Good Practice II Task
  Force. *Value Health.* 2014;17(1):5–14.
- National Lung Screening Trial Research Team. Reduced lung-cancer mortality with
  low-dose computed tomographic screening. *N Engl J Med.* 2011;365:395–409.
- de Koning HJ, et al. Reduced lung-cancer mortality with volume CT screening in a
  randomized trial (NELSON). *N Engl J Med.* 2020;382:503–513.
- US Preventive Services Task Force. Screening for lung cancer: US Preventive Services
  Task Force recommendation statement. *JAMA.* 2021;325(10):962–970.