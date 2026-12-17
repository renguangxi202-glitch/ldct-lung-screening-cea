# Decision Brief — Annual LDCT Lung-Cancer Screening (Illustrative)

**Question:** For a hypothetical programme of 100,000 eligible high-risk adults per year,
is annual low-dose CT (LDCT) screening cost-effective versus usual care, what is the
value of reducing decision uncertainty, and what would it cost to roll out over 5 years?

> **Read me first:** all model parameters are illustrative and drawn from published
> ranges; the population and uptake assumptions are hypothetical. This is a reproducible
> methods demonstration — not a policy recommendation or medical advice.

## 1. Headline result

| Strategy | Discounted cost | Discounted QALYs | Incremental cost | Incremental QALYs | ICER | Incremental NMB at $100k/QALY |
|---|---:|---:|---:|---:|---:|---:|
| Usual care | $10,362 | 12.5014 | — | — | — | — |
| Annual LDCT screening | $14,636 | 12.5533 | $4,274 | 0.0519 | **$82,366/QALY** | **+$915/person** |

- At a $100,000/QALY threshold, annual LDCT has a **69.8% probability of being cost-effective** in PSA.
- The **break-even LDCT price** at $100,000/QALY is **$270.76** per screen (base case $200; +35% headroom).
  At $50,000/QALY the break-even price falls to **$70.13**; at $150,000/QALY it rises to **$471.38**.

## 2. Value of information

| VOI metric | Base WTP = $100,000/QALY |
|---|---:|
| EVPI per eligible person | **$301** |
| Population EVPI (100,000 eligible/yr × 5 yrs, 3% discount) | **$142.0 million** |
| EVPPI — natural history (7 parameters) | $184/person (61% of EVPI) |
| EVPPI — costs (4 parameters) | $66/person (22%) |
| EVPPI — utilities (4 parameters) | $27/person (9%) |
| EVPPI — screening performance (2 parameters) | $0.2/person (<1%) |

Top single-parameter EVPPI: **lung-cancer incidence** ($39/person), **localized share
under screening** ($32), **localized cancer cost** ($18), **localized utility** ($17), and
**LDCT screen cost** ($11). EVPPI values are based on a GAM regression metamodel of 2,000
PSA draws; individual EVPPIs are not additive.

## 3. Two-way sensitivity and scenarios

- Across the 806-combination grid (annual incidence 0.3%–0.9%; LDCT price $100–$350),
  annual LDCT has positive incremental NMB at $100,000/QALY in **61.9%** of combinations.
  The cost-effectiveness boundary passes through roughly 0.33% incidence at an LDCT
  price of $100, 0.49% at $200, and 0.73% at $350.
- **High LDCT cost ($350)** alone turns base-case NMB negative (−$1,025/person; ICER
  $119,749/QALY). A **lower localized share under screening (52%)** also makes it
  cost-ineffective at $100,000/QALY (−$284/person; ICER $107,604/QALY).
- The **optimistic bundle** (adherence 100%, LDCT $100, localized share 72%, incidence
  0.9%/yr) yields +$6,949/person; the **conservative bundle** yields −$3,232/person.

## 4. Budget impact

Assumptions: 100,000 eligible adults, 5-year undiscounted horizon, uptake ramp
10% → 25% → 40% → 50% → 50%.

| Metric | Value |
|---|---:|
| 5-year net budget impact | **$32.5 million** |
| — screening + false-positive work-up | $36.9 million |
| — cancer-care offset | −$4.4 million |
| Peak annual net budget impact | $10.1 million (year 5) |
| PSA 5-year net budget impact (mean, 95% interval) | $32.3M ($12.6M – $52.0M) |
| Probability 5-year net budget impact > 0 | 99.8% |

## 5. What would change the decision?

1. **Screening price:** above ~$271 per LDCT, the base-case decision flips at $100,000/QALY.
2. **Incidence × price:** the case is most fragile at low incidence and high screen cost.
3. **Stage shift:** if screening localized share is only 52% rather than 62%, NMB turns negative.
4. **Natural-history uncertainty dominates research value:** 61% of EVPI comes from natural-history
   parameters, so a study targeting incidence, stage shift, progression and localized-disease
   costs would be worth more than another study of adherence or false-positive rates.

**Bottom line:** under the illustrative base case, annual LDCT screening is on the
cost-effective side of $100,000/QALY, and the value of resolving decision uncertainty is
large at population scale. The conclusion is sensitive to the screening price, incidence
and stage shift — exactly the uncertainties a real HTA would prioritise.