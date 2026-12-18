# Spec tests for genotyping.py: the per-target error pooled over cells, the
# binomial caller and its decision rule (genotyping.tex, sections 3-5), and the
# <sample>.csv and <sample>_targets.csv contracts.

import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import genotyping as gt

SPEC = Path(__file__).resolve().parents[2] / "docs" / "genotyping" / "genotyping.tex"


DIAGNOSTIC_COLUMNS = [
    "wt_reads", "wt_altlike_reads", "mixed_discarded", "subnmin_umis", "subnmin_reads",
]


def collapsed(*rows):
    """Collapsed consensus counts as COLLAPSE writes them: rows are
    (chr, start, ref, alt, gene, WT, MUT, OTH, barcode), optionally followed by
    a dict of the per-cell diagnostic columns, which default to 0."""
    records = []
    for row in rows:
        fields, diagnostics = (row[:9], row[9]) if len(row) > 9 else (row, {})
        records.append(
            [*fields[:8], *(diagnostics.get(c, 0) for c in DIAGNOSTIC_COLUMNS), fields[8]]
        )
    table = pd.DataFrame(
        records,
        columns=["chr", "start", "ref", "alt", "gene", "WT", "MUT", "OTH",
                 *DIAGNOSTIC_COLUMNS, "barcode"],
    )
    table.insert(2, "end", table["start"])
    return table


def snv(barcode, wt, mut, oth, **diagnostics):
    return ("chrF", 301, "A", "G", "SNV1", wt, mut, oth, barcode, diagnostics)


def deletion(barcode, wt, mut, oth, **diagnostics):
    return ("chrF", 1002, "T", "-TTA", "DEL", wt, mut, oth, barcode, diagnostics)


def is_na(x):
    return isinstance(x, float) and math.isnan(x)


# Spelled out rather than read from gt, so the contracts are pinned
OUTPUT_COLUMNS = [
    "cell", "target_id", "gene", "type", "WT", "MUT", "OTH",
    "P_s", "c_s", "P_null", "p", "genotype", "het_detect_lb", "negative_control",
]
ERROR_COLUMNS = [
    "target_id", "gene", "type", "N", "w", "d", "q_hat", "eps", "P_s", "floor_applied",
]
CONTAMINATION_COLUMNS = [
    "n_neg_cells", "n_neg_umis", "n_neg_mut", "c_s", "c_ub", "P_null", "mode", "null_status",
]
TARGET_COLUMNS = ERROR_COLUMNS + CONTAMINATION_COLUMNS + [
    "min_base_qual", "wt_reads", "wt_altlike_reads", "wt_altlike_frac",
    "mixed_discarded", "subnmin_umis", "subnmin_reads",
    "n_MUT", "n_WT", "n_undet", "n_MUT_single_umi", "n_MUT_neg",
    "one_umi_mut_frac_neg", "one_umi_mut_frac_other",
]
GENOTYPE_COL = OUTPUT_COLUMNS.index("genotype")
MIN_BASE_QUAL_COL = TARGET_COLUMNS.index("min_base_qual")


# Per-target error


def errors(*rows, error_floor=1e-4):
    return gt.target_error(gt.annotate(collapsed(*rows)), error_floor)


def test_n_and_w_pool_labelled_umis_over_cells():
    table = errors(snv("c1", 3, 1, 1), snv("c2", 5, 0, 2), snv("c3", 0, 0, 0))

    assert table[["N", "w"]].values.tolist() == [[12, 3]]


def test_snv_error_halves_the_oth_fraction():
    table = errors(snv("c1", 3, 1, 1), snv("c2", 5, 0, 2))

    assert table["d"].tolist() == [2]
    assert table["q_hat"].tolist() == pytest.approx([3 / 24])


def test_indel_error_is_the_oth_fraction():
    table = errors(deletion("c1", 3, 1, 1), deletion("c2", 5, 0, 2))

    assert table["d"].tolist() == [1]
    assert table["q_hat"].tolist() == pytest.approx([3 / 12])


def test_error_above_the_floor_is_used():
    table = errors(snv("c1", 2, 1, 1), error_floor=1e-4)

    assert table["P_s"].tolist() == pytest.approx([1 / 8])
    assert table["floor_applied"].tolist() == [False]


def test_error_below_the_floor_is_raised_to_it():
    table = errors(snv("c1", 4, 0, 0), error_floor=0.01)

    assert table["q_hat"].tolist() == [0.0]
    assert table["eps"].tolist() == [0.01]
    assert table["P_s"].tolist() == [0.01]
    assert table["floor_applied"].tolist() == [True]


def test_no_minimum_n_a_single_umi_estimates_the_error():
    table = errors(deletion("c1", 0, 0, 1), error_floor=1e-4)

    assert table[["N", "w", "q_hat", "P_s"]].values.tolist() == [[1, 1, 1.0, 1.0]]


def test_target_without_labelled_umis_has_no_estimate_and_sits_at_the_floor():
    table = errors(snv("c1", 0, 0, 0), snv("c2", 0, 0, 0), error_floor=1e-4)

    assert table["N"].tolist() == [0]
    assert is_na(table["q_hat"].tolist()[0])
    assert table["P_s"].tolist() == [1e-4]
    assert table["floor_applied"].tolist() == [True]


def test_targets_table_has_one_row_per_target_in_input_order():
    table = errors(
        deletion("c1", 1, 0, 0), snv("c1", 1, 0, 0),
        deletion("c2", 1, 0, 0), snv("c2", 1, 0, 0),
    )

    assert table.columns.tolist() == ERROR_COLUMNS
    assert table[["target_id", "gene", "type"]].values.tolist() == [
        ["chrF:1002:T>-TTA", "DEL", "INDEL"],
        ["chrF:301:A>G", "SNV1", "SNV"],
    ]


def test_errors_are_estimated_per_target_not_across_targets():
    table = errors(snv("c1", 3, 0, 1), deletion("c1", 4, 0, 0))

    assert table["q_hat"].tolist() == pytest.approx([1 / 8, 0.0])


# Caller


def call(mut, wt, p_s, min_mut_umis=1):
    p, called = gt.call(np.array([mut]), np.array([wt]), np.array([p_s]), min_mut_umis)
    return p[0], called[0]


def test_thresholds_are_named_constants():
    assert gt.MUT_P_MAX == 0.1
    assert gt.WT_P_MIN == 0.9


def test_p_is_the_binomial_upper_tail_of_mut_given_m_plus_k():
    # P(X >= 2), X ~ Bin(3, 0.5) = 3/8 + 1/8
    assert call(2, 1, 0.5)[0] == pytest.approx(0.5)


def test_tail_starts_at_j_0_so_only_mut_umis_is_not_p_0():
    p, called = call(1, 0, 1e-4)

    assert p == pytest.approx(1e-4)
    assert called == "MUT"


def test_no_wt_or_mut_umis_gives_nan_p_and_na_call():
    p, called = call(0, 0, 1e-4)
    assert math.isnan(p) and is_na(called)


def test_only_oth_umis_gives_nan_p_and_na_call():
    p, called = gt.call(np.array([0]), np.array([0]), np.array([0.2]), 1)
    assert math.isnan(p[0]) and is_na(called[0])


def test_no_mut_umis_and_two_wt_is_wt():
    p, called = call(0, 2, 1e-4)
    assert p == 1.0 and called == "WT"


def test_no_mut_umis_and_one_wt_is_undetermined():
    p, called = call(0, 1, 1e-4)
    assert p == 1.0 and is_na(called)


def test_p_below_0_1_is_mut():
    p, called = call(1, 2, 1e-4)
    assert p < 0.1 and called == "MUT"


def test_p_at_least_0_9_with_mut_umis_is_wt():
    p, called = call(1, 30000, 1e-4)
    assert p >= 0.9 and called == "WT"


def test_p_between_0_1_and_0_9_is_undetermined():
    p, called = call(1, 5000, 1e-4)
    assert 0.1 <= p < 0.9 and is_na(called)


def test_min_mut_umis_2_makes_a_single_mut_umi_undetermined():
    p, called = call(1, 2, 1e-4, min_mut_umis=2)
    assert p < 0.1 and is_na(called)


def test_min_mut_umis_2_calls_two_mut_umis_mut():
    assert call(2, 2, 1e-4, min_mut_umis=2)[1] == "MUT"


def test_min_mut_umis_2_keeps_wt_calls():
    assert call(0, 2, 1e-4, min_mut_umis=2)[1] == "WT"


def test_het_detect_lb_is_filled_for_wt_calls_only():
    lb = gt.het_detect_lb(
        np.array([2, 4, 3, 1]), np.array(["WT", "WT", "MUT", np.nan], dtype=object)
    )

    assert lb[:2].tolist() == [0.75, 0.9375]
    assert np.isnan(lb[2:]).all()


# The document's Table 1: p for a single MUT UMI at P_s = 1e-4, and its call


def _table_1():
    tex = SPEC.read_text()
    body = tex[tex.index("\\midrule"):tex.index("\\bottomrule")]
    rows = []
    for line in body.splitlines():
        cells = [c.strip() for c in line.rstrip("\\ ").split("&")]
        if len(cells) == 4:
            rows.append((int(cells[0]), int(cells[1]), cells[2], cells[3]))
    return rows


TABLE_1 = _table_1()


def test_table_1_is_read_from_the_document():
    assert [(m, k) for m, k, _, _ in TABLE_1] == [
        (1, 1), (1, 10), (1, 100), (1, 1000), (1, 5000),
    ]


@pytest.mark.parametrize("m, k, p_shown, call_shown", TABLE_1)
def test_table_1(m, k, p_shown, call_shown):
    p, called = call(m, k, 1e-4)

    decimals = len(re.sub(r"^\d*\.", "", p_shown))
    assert p == pytest.approx(float(p_shown), abs=0.5 * 10**-decimals)
    assert (called if isinstance(called, str) else "undetermined") == call_shown


# <sample>.csv


def test_target_id_is_chr_position_ref_and_alt_as_in_the_bed():
    assert gt.target_id("chr4", 54733160, "GAT", "-GAT") == "chr4:54733160:GAT>-GAT"
    assert gt.target_id("chrF", 301, "A", "G") == "chrF:301:A>G"


@pytest.mark.parametrize(
    "alt, expected",
    [("G", "SNV"), ("-T", "INDEL"), ("-TTA", "INDEL"), ("+GTC", "INDEL")],
)
def test_type_is_indel_for_bam_readcount_indel_alts_else_snv(alt, expected):
    assert gt.variant_type(alt) == expected


def test_output_table_has_the_v3_columns_one_row_per_cell_and_target():
    table, _ = gt.call_targets(
        collapsed(
            snv("c1", 2, 3, 0),
            deletion("c1", 0, 0, 0),
            snv("c2", 0, 0, 0),
        ),
        error_floor=1e-4,
    )

    assert table.columns.tolist() == OUTPUT_COLUMNS
    assert table[["cell", "target_id", "gene", "type"]].values.tolist() == [
        ["c1", "chrF:301:A>G", "SNV1", "SNV"],
        ["c1", "chrF:1002:T>-TTA", "DEL", "INDEL"],
        ["c2", "chrF:301:A>G", "SNV1", "SNV"],
    ]
    assert table[["WT", "MUT", "OTH"]].values.tolist() == [[2, 3, 0], [0, 0, 0], [0, 0, 0]]
    assert table["genotype"].tolist()[0] == "MUT"


def test_each_row_uses_its_targets_pooled_p_s():
    # SNV: w / 2N = 2 / 16; deletion: w / N = 2 / 8
    table, targets = gt.call_targets(
        collapsed(
            snv("c1", 4, 0, 1), snv("c2", 2, 0, 1),
            deletion("c1", 4, 0, 1), deletion("c2", 2, 0, 1),
        ),
        error_floor=1e-4,
    )

    assert table["P_s"].tolist() == pytest.approx([1 / 8, 1 / 8, 1 / 4, 1 / 4])
    assert targets["P_s"].tolist() == pytest.approx([1 / 8, 1 / 4])


def test_output_table_fills_het_detect_lb_for_wt_calls():
    table, _ = gt.call_targets(
        collapsed(snv("c1", 3, 0, 0), snv("c2", 2, 1, 0), snv("c3", 1, 0, 0)),
        error_floor=1e-4,
    )

    assert table["genotype"].tolist()[:2] == ["WT", "MUT"]
    assert table["het_detect_lb"].tolist()[0] == 0.875
    assert np.isnan(table["het_detect_lb"].tolist()[1:]).all()


def test_call_targets_passes_min_mut_umis_to_the_caller():
    table, _ = gt.call_targets(
        collapsed(snv("c1", 2, 1, 0), snv("c2", 2, 2, 0)),
        error_floor=1e-4,
        min_mut_umis=2,
    )

    assert is_na(table["genotype"].tolist()[0])
    assert table["genotype"].tolist()[1] == "MUT"


def test_call_targets_does_not_mutate_its_input():
    c = collapsed(snv("c1", 1, 2, 0))
    before = c.copy()

    gt.call_targets(c, error_floor=1e-4)

    pd.testing.assert_frame_equal(c, before)


# Per-target diagnostics


def targets_of(*rows, **kwargs):
    return gt.call_targets(collapsed(*rows), **kwargs)[1]


def test_targets_table_has_the_error_the_contamination_then_the_diagnostic_columns():
    assert targets_of(snv("c1", 2, 0, 0)).columns.tolist() == TARGET_COLUMNS


def test_min_base_qual_is_the_snv_threshold_at_snvs_and_0_at_indels():
    targets = targets_of(
        snv("c1", 2, 0, 0), deletion("c1", 2, 0, 0), snv_min_base_quality=25
    )

    assert targets["min_base_qual"].tolist() == [25, 0]


def test_indel_altlike_reads_pool_over_cells():
    targets = targets_of(
        deletion("c1", 2, 0, 0, wt_reads=8, wt_altlike_reads=1),
        deletion("c2", 1, 0, 0, wt_reads=4, wt_altlike_reads=2),
    )

    assert targets[["wt_reads", "wt_altlike_reads"]].values.tolist() == [[12, 3]]
    assert targets["wt_altlike_frac"].tolist() == [0.25]


def test_indel_altlike_frac_is_nan_without_wt_reads():
    targets = targets_of(deletion("c1", 0, 1, 0))

    assert targets[["wt_reads", "wt_altlike_reads"]].values.tolist() == [[0, 0]]
    assert is_na(targets["wt_altlike_frac"].tolist()[0])


def test_indel_diagnostic_columns_are_nan_at_snvs():
    targets = targets_of(snv("c1", 2, 0, 0, wt_reads=8, wt_altlike_reads=1))

    assert targets[["wt_reads", "wt_altlike_reads", "wt_altlike_frac"]].isna().all(axis=None)


def test_discarded_and_subnmin_totals_pool_over_cells_at_every_target():
    targets = targets_of(
        snv("c1", 1, 0, 0, mixed_discarded=1, subnmin_umis=2, subnmin_reads=3),
        snv("c2", 1, 0, 0, mixed_discarded=2, subnmin_umis=1, subnmin_reads=2),
        deletion("c1", 1, 0, 0, mixed_discarded=1, subnmin_umis=1, subnmin_reads=1),
    )

    assert targets[["mixed_discarded", "subnmin_umis", "subnmin_reads"]].values.tolist() == [
        [3, 3, 5],
        [1, 1, 1],
    ]


def test_call_counts_count_uncovered_cells_as_undetermined():
    targets = targets_of(
        snv("c1", 2, 1, 0),  # MUT, single UMI
        snv("c2", 2, 3, 0),  # MUT
        snv("c3", 3, 0, 0),  # WT
        snv("c4", 1, 0, 0),  # undetermined: m = 0, k < 2
        snv("c5", 0, 0, 0),  # undetermined: N = 0
        deletion("c1", 2, 0, 0),  # WT
    )

    assert targets[["n_MUT", "n_WT", "n_undet", "n_MUT_single_umi"]].values.tolist() == [
        [2, 1, 2, 1],
        [0, 1, 0, 0],
    ]


def test_min_mut_umis_2_leaves_no_single_umi_mut_calls():
    targets = targets_of(snv("c1", 2, 1, 0), snv("c2", 2, 2, 0), min_mut_umis=2)

    assert targets[["n_MUT", "n_WT", "n_undet", "n_MUT_single_umi"]].values.tolist() == [
        [1, 0, 1, 0],
    ]


# genotype.log


def test_summary_reports_cells_umis_and_genes():
    table, _ = gt.call_targets(
        collapsed(
            snv("c1", 2, 1, 0),
            deletion("c1", 3, 0, 1),
            snv("c2", 0, 0, 0),
            deletion("c2", 1, 0, 0),
            snv("c3", 0, 0, 0),
        ),
        error_floor=1e-4,
    )

    # UMIs per cell: c1 = 7, c2 = 1, c3 = 0; genes covered: 2, 1, 0
    assert gt.summarise(table) == [
        "Total number of cells: 3",
        "Total number of UMIs: 8",
        "Median UMI per cell: 1.0",
        "Median genes covered per cell: 1.0",
        "Fraction of cells with UMIs: 0.6666666666666666",
    ]


def test_call_summary_reports_calls_single_umi_muts_wt_depth_and_the_floor():
    table, targets = gt.call_targets(
        collapsed(
            snv("c1", 2, 1, 0),  # MUT, single UMI
            snv("c2", 2, 3, 0),  # MUT
            snv("c3", 3, 0, 0),  # WT, k = 3
            snv("c4", 1, 0, 0),  # undetermined
            deletion("c1", 2, 0, 1),  # WT, k = 2; q_hat = 1 / 8, above the floor
            deletion("c2", 5, 0, 0),  # WT, k = 5
        ),
        error_floor=1e-4,
    )

    # het_detect_lb of the WT calls: 0.875, 0.75 and 0.96875
    assert gt.summarise_calls(table, targets, min_mut_umis=1) == [
        "MUT calls: 2",
        "WT calls: 3",
        "Undetermined calls: 1",
        "MUT calls with m = 1: 1",
        "Fraction of MUT calls with m = 1: 0.5",
        "WT calls with k = 2: 1",
        "WT calls with k = 3: 1",
        "WT calls with k >= 4: 1",
        "Median het_detect_lb over WT calls: 0.875",
        "Minimum het_detect_lb over WT calls: 0.75",
        "Targets at the error floor (eps = 0.0001): 1 of 2: chrF:301:A>G",
        "min_mut_umis: 1",
    ]


def test_call_summary_without_calls_or_floored_targets():
    table, targets = gt.call_targets(
        collapsed(deletion("c1", 0, 0, 1)), error_floor=1e-4, min_mut_umis=2
    )

    assert gt.summarise_calls(table, targets, min_mut_umis=2) == [
        "MUT calls: 0",
        "WT calls: 0",
        "Undetermined calls: 1",
        "MUT calls with m = 1: 0",
        "Fraction of MUT calls with m = 1: nan",
        "WT calls with k = 2: 0",
        "WT calls with k = 3: 0",
        "WT calls with k >= 4: 0",
        "Median het_detect_lb over WT calls: nan",
        "Minimum het_detect_lb over WT calls: nan",
        "Targets at the error floor (eps = 0.0001): 0 of 1",
        "min_mut_umis: 2",
    ]


# CLI


def run_cli(tmp_path, *extra):
    run_cli_unchecked(tmp_path, *extra).check_returncode()
    return (
        (tmp_path / "S1.csv").read_text().splitlines(),
        (tmp_path / "S1_targets.csv").read_text().splitlines(),
    )


def test_cli_writes_the_sample_csv_without_an_index(tmp_path):
    lines, _ = run_cli(tmp_path)

    assert lines[0] == ",".join(OUTPUT_COLUMNS)
    assert lines[1].startswith("c1,chrF:301:A>G,SNV1,SNV,2,3,0,")
    assert lines[2].startswith("c1,chrF:1602:T>-T,HP,INDEL,1,1,0,")


def test_cli_writes_the_targets_csv_without_an_index(tmp_path):
    _, lines = run_cli(tmp_path)

    # The indel diagnostic columns are empty at the SNV, and wt_altlike_frac at
    # the indel, which has no WT reads
    # Without --negative_cells: no negative-control cells, c_s = 0, c_ub = 1,
    # P_null = P_s in the default relaxed mode (null_status no_negatives, still
    # informative), and the one-UMI test has no cells on either side here
    assert lines == [
        ",".join(TARGET_COLUMNS),
        "chrF:301:A>G,SNV1,SNV,8,0,2,0.0,0.0001,0.0001,True,0,0,0,0.0,1.0,0.0001,relaxed,no_negatives,20,,,,0,0,0,2,0,0,1,0,,",
        "chrF:1602:T>-T,HP,INDEL,2,0,1,0.0,0.0001,0.0001,True,0,0,0,0.0,1.0,0.0001,relaxed,no_negatives,0,0,0,,0,0,0,1,0,0,1,0,,",
    ]


def test_cli_snv_min_base_quality_is_reported_at_snv_targets(tmp_path):
    _, lines = run_cli(tmp_path, "--snv_min_base_quality", "25")

    min_base_qual = [line.split(",")[MIN_BASE_QUAL_COL] for line in lines[1:]]
    assert min_base_qual == ["25", "0"]


def test_cli_log_keeps_the_existing_lines_then_summarises_the_calls(tmp_path):
    run_cli(tmp_path, "--min_mut_umis", "2")

    lines = (tmp_path / "genotype.log").read_text().splitlines()
    assert lines[0] == "Genotyping mode: relaxed"
    assert lines[1] == "Total number of cells: 2"
    assert lines[5].startswith("Fraction of cells with UMIs: ")
    assert lines[6] == "MUT calls: 1"
    assert lines[17] == "min_mut_umis: 2"
    assert lines[18:] == [
        "Negative-control cells: 0",
        "Targets with c_s > 0: 0 of 2",
        "Uninformative targets (P_null = 1): 0 of 2",
        "MUT calls in negative-control cells: 0",
    ]


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_cli_log_opens_with_the_genotyping_mode(tmp_path, mode):
    # Strict mode needs negative-control cells (#143)
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\n")
    run_cli(
        tmp_path, "--genotyping_mode", mode,
        "--negative_cells", "negative.csv", "--sample", "S1",
    )

    assert (tmp_path / "genotype.log").read_text().splitlines()[0] == f"Genotyping mode: {mode}"


def test_cli_default_mode_is_relaxed(tmp_path):
    default = run_cli(tmp_path)
    relaxed = run_cli(tmp_path, "--genotyping_mode", "relaxed")

    assert default == relaxed


def test_cli_strict_mode_calls_with_the_upper_bound(tmp_path):
    # c2 is S1's negative-control cell: 1 MUT of 3 UMIs at the SNV, so
    # c_s = 1/3 and c_ub = Beta^-1(0.95; 2, 2) ~ 0.8647. The indel has no
    # negative-control UMIs: c_ub = 1, so P_null = 1 and its MUT call is lost.
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\n")
    lines, target_lines = run_cli(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
        "--genotyping_mode", "strict",
    )

    targets = [dict(zip(TARGET_COLUMNS, line.split(","))) for line in target_lines[1:]]
    assert [t["mode"] for t in targets] == ["strict", "strict"]
    assert [t["c_s"] for t in targets] == ["0.3333333333333333", "0.0"]
    assert float(targets[0]["c_ub"]) == pytest.approx(0.86465, abs=1e-5)
    assert targets[1]["c_ub"] == "1.0"
    assert float(targets[0]["P_null"]) == pytest.approx(0.0001 + 0.86465, abs=1e-5)
    assert targets[1]["P_null"] == "1.0"

    rows = [dict(zip(OUTPUT_COLUMNS, line.split(","))) for line in lines[1:]]
    assert [r["P_null"] for r in rows] == [targets[0]["P_null"], "1.0", targets[0]["P_null"]]
    # Relaxed mode calls c1 MUT at the indel (P_null = P_s); under the bound
    # no cell is MUT (p 0.98 for c1 at the SNV, 1 at the indel), and the
    # uninformative indel is NA, not WT
    assert "MUT" not in [r["genotype"] for r in rows]
    assert rows[1]["genotype"] == ""
    assert [t["null_status"] for t in targets] == ["ok", "no_negatives"]

    log = (tmp_path / "genotype.log").read_text().splitlines()
    assert "Uninformative targets (P_null = 1): 1 of 2: chrF:1602:T>-T (no_negatives)" in log


def test_cli_refuses_an_unknown_mode(tmp_path):
    with pytest.raises(subprocess.CalledProcessError):
        run_cli(tmp_path, "--genotyping_mode", "lenient")


def test_cli_min_mut_umis(tmp_path):
    lines, _ = run_cli(tmp_path, "--min_mut_umis", "2")

    genotypes = [line.split(",")[GENOTYPE_COL] for line in lines[1:]]
    assert genotypes == ["MUT", "", ""]


# Contamination from negative-control cells (genotype-v3, genotyping.tex section 6)


def contamination(*rows, negative_cells=(), error_floor=1e-4):
    table = gt.annotate(collapsed(*rows))
    return gt.target_contamination(table, gt.target_error(table, error_floor), set(negative_cells))


def test_without_negative_cells_c_s_is_0_and_p_null_is_p_s():
    targets = contamination(snv("c1", 2, 3, 0), snv("t1", 5, 1, 0))

    assert targets[["n_neg_cells", "n_neg_umis", "n_neg_mut"]].values.tolist() == [[0, 0, 0]]
    assert targets["c_s"].tolist() == [0.0]
    assert targets["P_null"].tolist() == targets["P_s"].tolist()


def test_c_s_is_the_mut_fraction_of_the_negative_cells_labelled_wt_and_mut_umis():
    # Negative cells t1 and t2: 1 + 0 MUT of (5 + 1) + (3 + 0) = 9 WT+MUT UMIs;
    # t2's OTH UMI is not counted. Cell c1 is not a negative-control cell.
    targets = contamination(
        snv("c1", 2, 3, 0), snv("t1", 5, 1, 0), snv("t2", 3, 0, 1),
        negative_cells=["t1", "t2"],
    )

    assert targets[["n_neg_cells", "n_neg_umis", "n_neg_mut"]].values.tolist() == [[2, 9, 1]]
    assert targets["c_s"].tolist() == [pytest.approx(1 / 9)]


def test_p_null_adds_the_contamination_to_the_error():
    # q_hat = 1 / (2 * 10) = 0.05 at the SNV; c_s = 1 / 4
    targets = contamination(
        snv("c1", 2, 3, 1), snv("t1", 3, 1, 0), negative_cells=["t1"],
    )

    assert targets["P_s"].tolist() == [0.05]
    assert targets["P_null"].tolist() == [pytest.approx(0.05 + 0.25)]


def test_p_null_is_capped_at_1():
    targets = contamination(snv("t1", 0, 2, 0), negative_cells=["t1"])

    assert targets["c_s"].tolist() == [1.0]
    assert targets["P_null"].tolist() == [1.0]


def test_negative_cells_without_umis_at_the_target_give_c_s_0():
    # t1 covers the deletion only; the SNV has no negative-control UMIs
    targets = contamination(
        snv("c1", 2, 3, 0), deletion("t1", 4, 0, 0), negative_cells=["t1"],
    )

    assert targets.set_index("target_id").loc["chrF:301:A>G", ["n_neg_cells", "n_neg_umis", "c_s"]].tolist() == [0, 0, 0.0]
    assert targets.set_index("target_id").loc["chrF:1002:T>-TTA", ["n_neg_cells", "n_neg_umis", "c_s"]].tolist() == [1, 4, 0.0]


def test_c_s_is_estimated_per_target():
    targets = contamination(
        snv("t1", 3, 1, 0), deletion("t1", 4, 0, 0), negative_cells=["t1"],
    )

    assert targets["c_s"].tolist() == [0.25, 0.0]


def test_negative_cells_listed_but_absent_from_the_counts_are_ignored():
    targets = contamination(snv("c1", 2, 3, 0), negative_cells=["t_missing"])

    assert targets["n_neg_cells"].tolist() == [0]
    assert targets["c_s"].tolist() == [0.0]


# The calls with c_s: a single MUT UMI is accepted when the cell has few WT
# UMIs and rejected when it has many (Table 2 of the document)


def calls_with_c_s(c_s, *cells):
    """Calls of (barcode, k, m) cells at an SNV whose negative-control cell shows
    c_s as its MUT fraction out of 100 UMIs; P_s stays at the floor."""
    rows = [snv(barcode, k, m, 0) for barcode, k, m in cells]
    rows.append(snv("neg", int(round(100 * (1 - c_s))), int(round(100 * c_s)), 0))
    table, _ = gt.call_targets(collapsed(*rows), negative_cells={"neg"})
    return table.set_index("cell").loc[[c for c, _, _ in cells], ["p", "genotype"]]


def test_single_mut_umi_alone_is_mut_at_c_s_0_03():
    result = calls_with_c_s(0.03, ("c1", 0, 1))

    assert result.loc["c1", "p"] == pytest.approx(0.0301)
    assert result.loc["c1", "genotype"] == "MUT"


def test_single_mut_umi_with_two_wt_is_still_mut_at_c_s_0_03():
    result = calls_with_c_s(0.03, ("c1", 2, 1))

    assert result.loc["c1", "p"] == pytest.approx(1 - (1 - 0.0301) ** 3)
    assert result.loc["c1", "genotype"] == "MUT"


def test_single_mut_umi_with_three_wt_is_undetermined_at_c_s_0_03():
    result = calls_with_c_s(0.03, ("c1", 3, 1))

    assert 0.1 <= result.loc["c1", "p"] < 0.9
    assert is_na(result.loc["c1", "genotype"])


def test_single_mut_umi_with_many_wt_is_not_mut_at_c_s_0_03():
    # A T cell with one contaminating MUT UMI among 40 WT UMIs
    result = calls_with_c_s(0.03, ("t_cell", 40, 1))

    assert result.loc["t_cell", "p"] > 0.5
    assert is_na(result.loc["t_cell", "genotype"])


def test_two_mut_umis_alone_are_mut_at_c_s_0_03():
    result = calls_with_c_s(0.03, ("c1", 0, 2))

    assert result.loc["c1", "p"] == pytest.approx(0.0301 ** 2)
    assert result.loc["c1", "genotype"] == "MUT"


def test_single_mut_umi_is_undetermined_when_c_s_is_large():
    # At c_s = 0.2 a lone MUT UMI is not distinguishable from contamination
    result = calls_with_c_s(0.2, ("c1", 0, 1))

    assert result.loc["c1", "p"] == pytest.approx(0.2001)
    assert is_na(result.loc["c1", "genotype"])


def test_wt_rule_is_unchanged_by_c_s():
    result = calls_with_c_s(0.03, ("c1", 2, 0), ("c2", 1, 0))

    assert result["genotype"].tolist()[0] == "WT"
    assert is_na(result["genotype"].tolist()[1])


def test_calls_without_negative_cells_equal_the_v2_calls():
    rows = [snv("c1", 2, 1, 0), snv("c2", 3, 0, 0), snv("c3", 1, 0, 0), snv("c4", 50, 1, 0)]
    v3, _ = gt.call_targets(collapsed(*rows))
    p_v2, calls_v2 = gt.call(v3["MUT"].values, v3["WT"].values, v3["P_s"].values)

    assert v3["p"].tolist() == pytest.approx(p_v2.tolist())
    assert [c if isinstance(c, str) else None for c in v3["genotype"]] == \
        [c if isinstance(c, str) else None for c in calls_v2]
    assert v3["c_s"].tolist() == [0.0] * 4
    assert not v3["negative_control"].any()


def test_negative_cells_are_called_too_and_flagged():
    table, _ = gt.call_targets(
        collapsed(snv("c1", 0, 1, 0), snv("t1", 10, 0, 0)), negative_cells={"t1"}
    )

    assert table["negative_control"].tolist() == [False, True]
    assert table.set_index("cell").loc["t1", "genotype"] == "WT"


# Contamination diagnostics in <sample>_targets.csv


def test_n_mut_neg_counts_mut_calls_in_negative_cells():
    # t1 shows 2 MUT of 2 UMIs: c_s = 1/3 over t1 and t2, and p for t1 is
    # (1/3 + 1e-4)^2 ~ 0.11, undetermined; t3 is a lone MUT UMI: p ~ 0.33, undetermined.
    # With c_s = 0 (no negative cells) both would be MUT.
    targets = targets_of(
        snv("c1", 0, 3, 0), snv("t1", 0, 2, 0), snv("t2", 4, 0, 0), snv("t3", 0, 1, 0),
        negative_cells={"t1", "t2", "t3"},
    )

    assert targets["c_s"].tolist() == [pytest.approx(3 / 7)]
    assert targets[["n_MUT", "n_MUT_neg"]].values.tolist() == [[1, 0]]


def test_n_mut_neg_is_nonzero_when_contamination_gets_through():
    # One negative cell with 1 MUT of 20 UMIs: c_s = 0.05, and another negative
    # cell with a lone MUT UMI: p = 0.0501 < 0.1, still called MUT
    targets = targets_of(
        snv("t1", 19, 1, 0), snv("t2", 0, 1, 0), negative_cells={"t1", "t2"},
    )

    assert targets["c_s"].tolist() == [pytest.approx(2 / 21)]
    assert targets["n_MUT_neg"].tolist() == [1]


def test_one_umi_test_splits_single_umi_cells_by_negative_status():
    # Single-UMI cells: negative t1 (MUT), t2 (WT), t3 (WT) -> 1/3;
    # other c1 (MUT), c2 (MUT), c3 (WT) -> 2/3. c4 has two UMIs and is not counted.
    targets = targets_of(
        snv("t1", 0, 1, 0), snv("t2", 1, 0, 0), snv("t3", 1, 0, 0),
        snv("c1", 0, 1, 0), snv("c2", 0, 1, 0), snv("c3", 1, 0, 0), snv("c4", 1, 1, 0),
        negative_cells={"t1", "t2", "t3"},
    )

    assert targets["one_umi_mut_frac_neg"].tolist() == [pytest.approx(1 / 3)]
    assert targets["one_umi_mut_frac_other"].tolist() == [pytest.approx(2 / 3)]


def test_one_umi_test_is_nan_without_single_umi_cells():
    targets = targets_of(snv("c1", 2, 2, 0), snv("t1", 3, 0, 0), negative_cells={"t1"})

    assert is_na(targets["one_umi_mut_frac_neg"].iloc[0])
    assert is_na(targets["one_umi_mut_frac_other"].iloc[0])


def test_one_umi_test_counts_oth_only_cells_as_uncovered():
    # c1 has one OTH UMI and no WT or MUT UMI: not a single-UMI cell
    targets = targets_of(snv("c1", 0, 0, 1), snv("c2", 1, 0, 0))

    assert is_na(targets["one_umi_mut_frac_neg"].iloc[0])
    assert targets["one_umi_mut_frac_other"].tolist() == [0.0]


# Strict mode (v3-ub): the one-sided 95 % Clopper-Pearson upper bound c_ub on
# the contamination rate (versions.md section 10)


def test_upper_bound_confidence_is_a_named_constant():
    assert gt.UB_CONFIDENCE == 0.95


@pytest.mark.parametrize("n, expected", [(10, 0.259), (30, 0.095)])
def test_upper_bound_with_no_mut_negatives_is_1_minus_0_05_to_the_1_over_n(n, expected):
    bound = gt.contamination_upper_bound(0, n)

    assert bound == pytest.approx(1 - 0.05 ** (1 / n))
    assert bound == pytest.approx(expected, abs=5e-4)


def test_upper_bound_without_negative_umis_is_1():
    assert gt.contamination_upper_bound(0, 0) == 1.0


@pytest.mark.parametrize("n", [1, 2, 37])
def test_upper_bound_when_every_negative_umi_is_mut_is_1(n):
    assert gt.contamination_upper_bound(n, n) == 1.0


@pytest.mark.parametrize("x, n", [(1, 2), (1, 9), (3, 100), (49, 50), (0, 1)])
def test_upper_bound_is_at_least_the_point_estimate(x, n):
    assert gt.contamination_upper_bound(x, n) >= x / n


def mode_counts():
    """An SNV whose negative-control cells show 1 MUT of 20 UMIs (c_s = 0.05,
    c_ub ~ 0.2161) and a deletion whose negatives show 0 of 10 (c_s = 0,
    c_ub ~ 0.2589), with tumour cells c1-c4 at each."""
    return collapsed(
        snv("t1", 10, 1, 0), snv("t2", 9, 0, 0),
        snv("c1", 0, 1, 0), snv("c2", 2, 1, 0), snv("c3", 0, 2, 0), snv("c4", 3, 0, 0),
        deletion("t1", 10, 0, 0),
        deletion("c1", 0, 1, 0), deletion("c2", 1, 1, 0), deletion("c3", 0, 3, 0),
        deletion("c4", 4, 0, 0),
    )


NEGATIVES = {"t1", "t2"}


def test_genotyping_modes_are_relaxed_and_strict():
    assert gt.GENOTYPING_MODES == ("relaxed", "strict")


def test_default_mode_is_relaxed():
    default = gt.call_targets(mode_counts(), negative_cells=NEGATIVES)
    relaxed = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="relaxed")

    for d, r in zip(default, relaxed):
        assert d.to_csv(index=False) == r.to_csv(index=False)


def test_relaxed_null_is_the_error_plus_the_point_estimate():
    table, targets = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="relaxed")

    assert targets["c_s"].tolist() == pytest.approx([1 / 20, 0.0])
    assert targets["P_null"].tolist() == pytest.approx([1e-4 + 1 / 20, 1e-4])
    assert table.groupby("target_id", sort=False)["P_null"].first().tolist() == \
        pytest.approx([1e-4 + 1 / 20, 1e-4])


def test_strict_null_is_the_error_plus_the_upper_bound():
    # c_ub: Beta^-1(0.95; 2, 19) for 1 of 20, and 1 - 0.05^(1/10) for 0 of 10
    table, targets = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="strict")

    assert targets["c_ub"].tolist() == pytest.approx([0.21611, 0.25887], abs=1e-5)
    assert targets["P_null"].tolist() == pytest.approx(
        [1e-4 + 0.21611, 1e-4 + 0.25887], abs=1e-5
    )
    # The per-cell P_null is the null the call used
    assert table.groupby("target_id", sort=False)["P_null"].first().tolist() == \
        targets["P_null"].tolist()


def test_strict_null_is_capped_at_1():
    # No negative-control UMIs: c_ub = 1, so P_null = min(1, P_s + 1) = 1
    _, targets = gt.call_targets(collapsed(snv("c1", 2, 1, 1)), mode="strict")

    assert targets["c_ub"].tolist() == [1.0]
    assert targets["P_null"].tolist() == [1.0]


def test_strict_mode_drops_calls_that_relaxed_mode_makes():
    relaxed, _ = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="relaxed")
    strict, _ = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="strict")
    mut = lambda t: set(zip(*t.loc[t["genotype"] == "MUT", ["cell", "target_id"]].values.T))

    # A lone MUT UMI passes the point-estimate null but not the bound
    assert ("c1", "chrF:301:A>G") in mut(relaxed) - mut(strict)
    assert ("c3", "chrF:1002:T>-TTA") in mut(strict)
    assert mut(strict) < mut(relaxed)


def test_strict_calls_equal_the_versions_md_section_10_recall():
    # The scored v3-ub re-call (versions.md section 10, mat94.py), run verbatim
    # on the relaxed (v3) run's tables
    from scipy.stats import beta

    def cpu(x, n):
        return 1.0 if n == 0 or x >= n else float(beta.ppf(0.95, x + 1, n - x))

    calls, targets = gt.call_targets(mode_counts(), negative_cells=NEGATIVES)
    targets["P_null_ub"] = np.minimum(1.0, targets["P_s"] +
        [cpu(x, n) for x, n in zip(targets["n_neg_mut"], targets["n_neg_umis"])])
    calls = calls.merge(targets[["target_id", "P_null_ub"]], on="target_id")
    calls["p_ub"], calls["genotype_ub"] = gt.call(calls["MUT"].values, calls["WT"].values,
                                                  calls["P_null_ub"].values, min_mut_umis=1)

    strict, _ = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode="strict")
    assert strict["genotype"].fillna("NA").tolist() == calls["genotype_ub"].fillna("NA").tolist()
    assert strict["p"].tolist() == pytest.approx(calls["p_ub"].tolist(), nan_ok=True)
    assert (strict["genotype"] == "MUT").sum() > 0


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_both_modes_carry_c_s_c_ub_and_the_mode_in_the_same_columns(mode):
    table, targets = gt.call_targets(mode_counts(), negative_cells=NEGATIVES, mode=mode)

    assert table.columns.tolist() == OUTPUT_COLUMNS
    assert targets.columns.tolist() == TARGET_COLUMNS
    assert targets["mode"].tolist() == [mode, mode]
    assert targets["c_s"].tolist() == pytest.approx([1 / 20, 0.0])
    assert targets["c_ub"].tolist() == pytest.approx([0.21611, 0.25887], abs=1e-5)


# The uninformative-target guard (#142): P_null = 1 gives NA, in both modes


def guard_counts():
    """An SNV whose negative-control cell t1 shows only MUT UMIs (x = n = 2, so
    c_s = c_ub = 1 and P_null = 1 in both modes), and a deletion with a usable
    null (t1: 0 MUT of 10). Cells c1-c4 cover both targets; c1 and c4 have no
    MUT UMI and k >= 2, which call() alone calls WT."""
    return collapsed(
        snv("t1", 0, 2, 0),
        snv("c1", 3, 0, 0), snv("c2", 1, 2, 0), snv("c3", 0, 4, 0), snv("c4", 2, 0, 0),
        deletion("t1", 10, 0, 0),
        deletion("c1", 3, 0, 0), deletion("c2", 0, 2, 0), deletion("c3", 1, 1, 0),
        deletion("c4", 2, 0, 0),
    )


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_a_target_whose_null_reaches_1_is_na_in_every_cell(mode):
    table, targets = gt.call_targets(guard_counts(), negative_cells={"t1"}, mode=mode)

    at_snv = table[table["target_id"] == "chrF:301:A>G"]
    assert targets["P_null"].tolist()[0] == 1.0
    # Every cell is NA, including c1 and c4 (m = 0, k >= 2), and no WT
    assert at_snv["genotype"].isna().all()
    assert at_snv["het_detect_lb"].isna().all()
    assert targets[["n_MUT", "n_WT", "n_undet"]].values.tolist()[0] == [0, 0, 5]


@pytest.mark.parametrize("mode, expected", [
    # P_null = 1e-4 (c_s = 0): c2 (m = 2) and c3 (m = 1, k = 1, p ~ 2e-4) MUT
    ("relaxed", ["WT", "MUT", "MUT", "WT"]),
    # P_null ~ 0.2590 (c_ub = 1 - 0.05^(1/10)): c2 p ~ 0.067 MUT, c3 p ~ 0.45 NA
    ("strict", ["WT", "MUT", "NA", "WT"]),
])
def test_the_guard_leaves_a_target_with_a_null_below_1_as_before(mode, expected):
    # c1 and c4 (m = 0, k >= 2) stay WT where P_null < 1
    table, targets = gt.call_targets(guard_counts(), negative_cells={"t1"}, mode=mode)

    at_del = table[(table["target_id"] == "chrF:1002:T>-TTA") & (table["cell"] != "t1")]
    assert targets["P_null"].tolist()[1] < 1
    assert at_del["genotype"].fillna("NA").tolist() == expected


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_the_guard_changes_no_mut_call_and_no_p(mode):
    # Only WT turns into NA: MUT calls and p are those of call() with each
    # row's P_null, at every target
    table, _ = gt.call_targets(guard_counts(), negative_cells={"t1"}, mode=mode)
    p, expected = gt.call(table["MUT"].values, table["WT"].values, table["P_null"].values)

    assert (table["genotype"] == "MUT").tolist() == (expected == "MUT").tolist()
    assert table["p"].tolist() == pytest.approx(p.tolist(), nan_ok=True)
    assert ((expected == "WT") & table["genotype"].isna()).sum() > 0


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_null_status_says_why_the_null_may_reach_1(mode):
    # SNV: t1 shows 2 MUT of 2 (all_negatives_mut); deletion: 0 MUT of 10
    # (ok); insertion: no negative-control UMI (no_negatives)
    counts = pd.concat([
        guard_counts(),
        collapsed(("chrF", 1301, "A", "+GTC", "INS", 2, 1, 0, "c1")),
    ])
    _, targets = gt.call_targets(counts, negative_cells={"t1"}, mode=mode)

    assert targets["null_status"].tolist() == ["all_negatives_mut", "ok", "no_negatives"]


def test_no_negatives_stays_informative_in_relaxed_mode_only():
    # Relaxed: P_null = P_s, the cell is called. Strict: P_null = 1, NA.
    counts = collapsed(snv("c1", 1, 2, 0))
    relaxed_calls, relaxed = gt.call_targets(counts, mode="relaxed")
    strict_calls, strict = gt.call_targets(counts, mode="strict")

    assert relaxed["null_status"].tolist() == strict["null_status"].tolist() == ["no_negatives"]
    assert relaxed["P_null"].tolist() == [1e-4]
    assert relaxed_calls["genotype"].tolist() == ["MUT"]
    assert strict["P_null"].tolist() == [1.0]
    assert strict_calls["genotype"].isna().all()


def test_an_unknown_mode_is_refused():
    with pytest.raises(ValueError, match="relaxed"):
        gt.call_targets(mode_counts(), mode="lenient")


def test_upper_bound_takes_arrays():
    bounds = gt.contamination_upper_bound(np.array([0, 0, 2, 1]), np.array([0, 10, 2, 9]))

    assert bounds.tolist() == pytest.approx([1.0, 1 - 0.05 ** 0.1, 1.0, 0.4291], abs=1e-4)


# read_negative_cells


def test_read_negative_cells_without_a_file_is_empty():
    assert gt.read_negative_cells(None) == set()
    assert gt.read_negative_cells(None, "S1") == set()


def test_read_negative_cells_keeps_the_samples_rows(tmp_path):
    path = tmp_path / "negative.csv"
    path.write_text("sample,cell\nS1,AAAC\nS1,AAAG\nS2,TTTT\n")

    assert gt.read_negative_cells(path, "S1") == {"AAAC", "AAAG"}
    assert gt.read_negative_cells(path, "S3") == set()
    assert gt.read_negative_cells(path) == {"AAAC", "AAAG", "TTTT"}


def test_read_negative_cells_requires_sample_and_cell_columns(tmp_path):
    path = tmp_path / "negative.csv"
    path.write_text("barcode\nAAAC\n")

    with pytest.raises(ValueError, match="cell"):
        gt.read_negative_cells(path, "S1")


# genotype.log contamination lines


def test_contamination_summary_without_negative_cells():
    table, targets = gt.call_targets(collapsed(snv("c1", 2, 1, 0), deletion("c1", 2, 0, 0)))

    assert gt.summarise_contamination(table, targets) == [
        "Negative-control cells: 0",
        "Targets with c_s > 0: 0 of 2",
        "Uninformative targets (P_null = 1): 0 of 2",
        "MUT calls in negative-control cells: 0",
    ]


@pytest.mark.parametrize("mode", ["relaxed", "strict"])
def test_contamination_summary_lists_the_uninformative_targets(mode):
    table, targets = gt.call_targets(guard_counts(), negative_cells={"t1"}, mode=mode)

    assert gt.summarise_contamination(table, targets)[2] == \
        "Uninformative targets (P_null = 1): 1 of 2: chrF:301:A>G (all_negatives_mut)"


def test_contamination_summary_lists_strict_targets_without_negatives():
    table, targets = gt.call_targets(
        collapsed(snv("c1", 2, 1, 0), deletion("c1", 2, 0, 0)), mode="strict"
    )

    assert gt.summarise_contamination(table, targets)[2] == (
        "Uninformative targets (P_null = 1): 2 of 2: "
        "chrF:301:A>G (no_negatives), chrF:1002:T>-TTA (no_negatives)"
    )


def test_contamination_summary_names_the_targets_with_c_s_and_counts_leaks():
    table, targets = gt.call_targets(
        collapsed(
            snv("t1", 19, 1, 0), snv("t2", 0, 1, 0), deletion("t1", 5, 0, 0), snv("c1", 0, 2, 0),
        ),
        negative_cells={"t1", "t2"},
    )

    assert gt.summarise_contamination(table, targets) == [
        "Negative-control cells: 2",
        "Targets with c_s > 0: 1 of 2: chrF:301:A>G (0.09524)",
        "Uninformative targets (P_null = 1): 0 of 2",
        "MUT calls in negative-control cells: 1",
    ]


# CLI with --negative_cells


def test_cli_negative_cells_set_c_s_for_the_named_sample(tmp_path):
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\nS2,c1\n")
    lines, target_lines = run_cli(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1"
    )

    # c2 is S1's negative-control cell: 1 MUT of 3 UMIs at the SNV
    rows = [line.split(",") for line in lines[1:]]
    assert [r[OUTPUT_COLUMNS.index("negative_control")] for r in rows] == ["False", "False", "True"]
    assert [r[OUTPUT_COLUMNS.index("c_s")] for r in rows] == [
        "0.3333333333333333", "0.0", "0.3333333333333333",
    ]
    snv_target = target_lines[1].split(",")
    assert snv_target[TARGET_COLUMNS.index("n_neg_cells")] == "1"
    assert snv_target[TARGET_COLUMNS.index("n_neg_umis")] == "3"
    assert snv_target[TARGET_COLUMNS.index("c_s")] == "0.3333333333333333"

    log = (tmp_path / "genotype.log").read_text().splitlines()
    assert log[-4] == "Negative-control cells: 1"
    assert log[-3] == "Targets with c_s > 0: 1 of 2: chrF:301:A>G (0.3333)"
    assert log[-2] == "Uninformative targets (P_null = 1): 0 of 2"


def test_cli_negative_cells_of_another_sample_are_ignored(tmp_path):
    (tmp_path / "negative.csv").write_text("sample,cell\nS2,c2\n")
    _, target_lines = run_cli(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1"
    )

    assert target_lines[1].split(",")[TARGET_COLUMNS.index("n_neg_cells")] == "0"


# Negative-control match checks (#143): a --negative_cells list that matches no
# cell of the sample (a barcode format such as a -1 suffix, or a sample name
# that differs from the samplesheet) is an error in strict mode and a warning
# in relaxed mode


def run_cli_unchecked(tmp_path, *extra):
    """run_cli without check=True: the completed process, for its exit code and stderr."""
    collapsed(
        snv("c1", 2, 3, 0),
        ("chrF", 1602, "T", "-T", "HP", 1, 1, 0, "c1"),
        snv("c2", 2, 1, 0),
    ).to_csv(tmp_path / "counts.tsv", index=False)
    return subprocess.run(
        [
            sys.executable, str(Path(gt.__file__)),
            "--input", "counts.tsv",
            "--output", "S1.csv",
            "--targets_output", "S1_targets.csv",
            *extra,
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )


def test_cli_strict_mode_with_negatives_in_another_barcode_format_fails(tmp_path):
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2-1\n")
    result = run_cli_unchecked(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
        "--genotyping_mode", "strict",
    )

    assert result.returncode != 0
    assert "none of the 1 negative-control cells that --negative_cells lists for sample S1 has counts" in result.stderr
    assert "barcode format" in result.stderr
    assert not (tmp_path / "S1.csv").exists()


def test_cli_strict_mode_with_negatives_of_another_sample_name_fails(tmp_path):
    (tmp_path / "negative.csv").write_text("sample,cell\nS1_E,c2\n")
    result = run_cli_unchecked(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
        "--genotyping_mode", "strict",
    )

    assert result.returncode != 0
    assert "--negative_cells lists no cells for sample S1" in result.stderr
    assert "sample column" in result.stderr


def test_cli_strict_mode_without_negative_cells_fails(tmp_path):
    result = run_cli_unchecked(tmp_path, "--genotyping_mode", "strict")

    assert result.returncode != 0
    assert "every target's null would be 1" in result.stderr


def test_cli_relaxed_mode_with_unmatched_negatives_warns_and_keeps_the_calls(tmp_path):
    without = run_cli(tmp_path)
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2-1\n")
    result = run_cli_unchecked(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
    )

    assert result.returncode == 0
    assert "WARNING: none of the 1 negative-control cells" in result.stderr
    log = (tmp_path / "genotype.log").read_text().splitlines()
    assert log[0] == "Genotyping mode: relaxed"
    assert log[1].startswith("Warning: none of the 1 negative-control cells")
    assert "c_s = 0 at every target" in log[1]
    # c_s = 0, as without the file: identical tables
    assert (
        (tmp_path / "S1.csv").read_text().splitlines(),
        (tmp_path / "S1_targets.csv").read_text().splitlines(),
    ) == without


def test_cli_relaxed_mode_without_negative_cells_warns_nothing(tmp_path):
    result = run_cli_unchecked(tmp_path)

    assert result.returncode == 0
    assert result.stderr == ""
    assert not any(
        line.startswith("Warning:")
        for line in (tmp_path / "genotype.log").read_text().splitlines()
    )


def test_cli_log_reports_how_many_listed_negatives_matched_the_sample(tmp_path):
    # c2 is in the counts, c9 is not
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\nS1,c9\nS2,c1\n")
    run_cli(tmp_path, "--negative_cells", "negative.csv", "--sample", "S1")

    log = (tmp_path / "genotype.log").read_text().splitlines()
    assert log[1] == "Negative-control cells with counts: 1 of 2 listed for sample S1"
    assert log[2] == "Total number of cells: 2"


def test_cli_strict_mode_with_min_mut_umis_2_warns_and_runs(tmp_path):
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\n")
    result = run_cli_unchecked(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
        "--genotyping_mode", "strict", "--min_mut_umis", "2",
    )

    assert result.returncode == 0
    assert "WARNING: strict mode with min_mut_umis = 2 was never measured" in result.stderr
    log = (tmp_path / "genotype.log").read_text().splitlines()
    assert log[1].startswith("Warning: strict mode with min_mut_umis = 2 was never measured")
    assert "m_min = 1" in log[1]
    assert (tmp_path / "S1.csv").exists()


@pytest.mark.parametrize("extra", [["--min_mut_umis", "1"], ["--min_mut_umis", "2", "--genotyping_mode", "relaxed"]])
def test_cli_measured_mode_and_min_mut_umis_combinations_do_not_warn(tmp_path, extra):
    (tmp_path / "negative.csv").write_text("sample,cell\nS1,c2\n")
    result = run_cli_unchecked(
        tmp_path, "--negative_cells", "negative.csv", "--sample", "S1",
        "--genotyping_mode", "strict", *extra,
    )

    assert result.returncode == 0
    assert result.stderr == ""
