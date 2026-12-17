# k_min decision (#114), applied mechanically

## Referent and cost inputs

| class | n targets | a_ref | k | P binom | P BB(rho med) | cost neg median | neg worst | n pts |
|---|---|---|---|---|---|---|---|---|
| SNV | 7 | 0.347 | 3 | 0.279 | 0.573 | 0.456 | 0.643 | 5 |
| SNV | 7 | 0.347 | 4 | 0.182 | 0.555 | 0.587 | 0.762 | 5 |
| SNV | 7 | 0.347 | 5 | 0.119 | 0.541 | 0.627 | 0.786 | 5 |
| indel | 3 | 0.102 | 3 | 0.724 | 0.842 | 0.300 | 0.667 | 5 |
| indel | 3 | 0.102 | 4 | 0.650 | 0.827 | 0.581 | 1.000 | 5 |
| indel | 3 | 0.102 | 5 | 0.583 | 0.816 | 0.725 | 1.000 | 5 |

## Decision (alpha 0.10, cap 30 %)

- **SNV: k_min = 3**; alpha met: False
- **indel: k_min = 3**; alpha met: False
- Collapsed: k_min = 3

## Sensitivity grid (SNV / indel k_min)

| alpha \ cap | 20 % | 30 % | 40 % |
|---|---|---|---|
| 0.05 | 3 / 3 | 3 / 3 | 3 / 3 |
| 0.10 | 3 / 3 | 3 / 3 | 3 / 3 |
| 0.15 | 3 / 3 | 3 / 3 | 3 / 3 |

## Reported only

### Cost, tumour compartment and v3-ub (median / worst over patients)

| class | k | tum v3 | neg ub |
|---|---|---|---|
| SNV | 3 | 0.112 / 0.316 | 0.465 / 0.675 |
| SNV | 4 | 0.137 / 0.406 | 0.603 / 0.800 |
| SNV | 5 | 0.188 / 0.460 | 0.644 / 0.825 |
| indel | 3 | 0.162 / 0.667 | 0.316 / 0.667 |
| indel | 4 | 0.299 / 0.667 | 0.581 / 1.000 |
| indel | 5 | 0.409 / 1.000 | 0.725 / 1.000 |

### D5: clause WT calls, tumour compartment, clonal targets (sum over patients)

| class | ver | WT from clause | of all WT |
|---|---|---|---|
| SNV | ub | 171 | 0.1040 |
| SNV | v1 | 0 | 0.0000 |
| SNV | v1b | 0 | 0.0000 |
| SNV | v3 | 148 | 0.0912 |
| indel | ub | 7 | 0.0023 |
| indel | v1 | 0 | 0.0000 |
| indel | v1b | 0 | 0.0000 |
| indel | v3 | 1 | 0.0003 |

### D1 plateau (v3)

| class | patients | plateau k range |
|---|---|---|
| SNV | 5 | 3.0–3.0 |
| indel | 5 | 5.0–5.0 |
