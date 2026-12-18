# Het-exclusion survivors of the replaced WT clause (ticket 158, map 106)

Test: p >= 0.9, k >= 3, P(X <= m) <= 0.1, X ~ Bin(m + k, a_ref). Input: D5 (WT, m >= 1) at clonal targets. Reported only.

| comp | class | a_ref | version | D5 | survivors | fail p | fail k | fail tail | only k | only tail | k+tail |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tum | SNV | 0.347 | v3-ub | 171 | 0 | 0 | 163 | 171 | 0 | 8 | 163 |
| tum | SNV | 0.347 | v3 | 148 | 0 | 0 | 143 | 148 | 0 | 5 | 143 |
| tum | indel | 0.102 | v3-ub | 7 | 0 | 0 | 1 | 7 | 0 | 6 | 1 |
| tum | indel | 0.102 | v3 | 1 | 0 | 0 | 1 | 1 | 0 | 0 | 1 |
| tum | indel | 0.347 | v3-ub | 7 | 5 | 0 | 1 | 2 | 0 | 1 | 1 |
| tum | indel | 0.347 | v3 | 1 | 0 | 0 | 1 | 1 | 0 | 0 | 1 |
| neg | SNV | 0.347 | v3-ub | 19 | 0 | 0 | 17 | 19 | 0 | 2 | 17 |
| neg | SNV | 0.347 | v3 | 15 | 0 | 0 | 13 | 15 | 0 | 2 | 13 |
