"""Pre-registered constants for #170 (decisions-166 §8). Changing any value after the addendum commit is a
protocol deviation and must be reported as such."""

# scope (decisions-166 §7, issue #170)
PATIENTS = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "AML4", "AML5"]  # all of common89 minus exclusions
EXCLUDED_PATIENTS = {"sAML1": "no valid clonal control; T8 contamination unexplained (#171)",
                     "PALM21_E": "no copy-aware CCF"}
EXCLUDED_TARGETS = {("PALM07_E", "T3"): "CCF interval [0.72, 1.12] mostly >= 0.8"}
STATES = ["HSC_MPP", "Early_myeloid", "Late_myeloid"]  # aggregated_ct, primary partition
MIN_STATE_CELLS = 50   # covered tumour cells per qualifying state
MIN_STATES = 2

# model
RHO_REFERENT = "q113 C7 v3 fits at the #114 SNV referent targets (kmin_alpha_referent.tsv)"
DEPTH_CAP = 5          # permutation strata: n = 1, 2, 3, 4, >= 5

# gate 4 (detectability)
MIN_D_LO = 0.15        # lower 95 % profile bound of a - e

# eligibility power
DELTA_F = 0.2
POWER_MIN = 0.8
POWER_SIMS = 1000      # per pairwise contrast
SIM_PERMS = 199        # permutations inside each simulated dataset (power and gate 1)
ALPHA = 0.05
F0_CLIP = (0.10, 0.90)  # baseline f = WES CCF clipped to this range

# gate 1 (simulation)
GATE1_SIMS = 2000      # per scenario
GATE1_DELTAS = [0.0, 0.1, 0.2, 0.3]
GATE1_TYPE1_MAX = 0.06
GATE1_COVERAGE_MIN = 0.93
# gate 3 (negative-control pseudo-state)
GATE3_F_UB_MAX = 0.10

# fits (stage C)
B_PERM = 10000         # primary permutation draws
B_BOOT = 2000          # secondary parametric bootstrap draws
B_CI_BOOT = 1000       # nonparametric bootstrap for boundary CIs and for delta-f intervals
EQUIV_BOUND = 0.20     # |delta f| bound; "flat" = 90 % CI of every pairwise delta within +-0.20
HOLM_ALPHA = 0.05
C_RELAXED_FACTOR = 1.66

# option 2 spike-in (decisions-166 §3)
OPT2_D = 0.25          # signature shift in carriers, in SD of the score
OPT2_ALPHA = 0.05 / 50  # 50 Hallmark sets
OPT2_SIMS = 1000

# seeds: each array task uses numpy SeedSequence([SEED, task_id])
SEEDS = dict(power=1701001, gate1=1701002, gate3_split=1701003, perm=1701004, boot=1701005,
             ci_boot=1701006, sens=1701007)
