"""Database creation: scores must be identical to Cluster-Buster's (expected outputs in data/cbust)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.feather as pf
import pytest

from pycistarget._cbust import Sequences, score_motifs
from pycistarget.cli.pycistarget import main
from pycistarget.create_database import (
    motif_rng,
    motif_seed,
    rank_motif_scores,
    rankings_from_scores,
    read_motif_list,
    score_regions,
)
from pycistarget.database import FeatherCisTargetDatabase

DATA = Path(__file__).parent / "data" / "cbust"
MOTIFS = ["jaspar__MA0130.1", "metacluster_52.4", "weighted"]
BG_PADDING = 1000


def _expected(motif: str, bg_range: int, mask: bool, names: list[str]) -> np.ndarray:
    """Cluster-Buster's output, read like create_cisTarget_databases does (missing regions: 0)."""
    path = DATA / f"expected.{motif}.r{bg_range}.{'mask' if mask else 'nomask'}.txt"
    df = pd.read_csv(
        path,
        sep="\t",
        header=0,
        names=["seq_name", "crm_score"],
        index_col="seq_name",
        usecols=["seq_name", "crm_score"],
        dtype={"seq_name": str, "crm_score": np.float32},
        engine="c",
    )
    return df["crm_score"].reindex(names, fill_value=0).to_numpy(np.float32)


@pytest.mark.parametrize("bg_range, mask", [(10_000, True), (1_500, True), (10_000, False)])
@pytest.mark.parametrize("n_threads", [1, 3])
def test_scores_identical_to_cluster_buster(bg_range, mask, n_threads):
    sequences = Sequences(str(DATA / "regions.fa"), mask=mask)
    scores = score_motifs(
        sequences,
        [str(DATA / f"{m}.cb") for m in MOTIFS],
        bg_padding=BG_PADDING,
        bg_range=bg_range,
        n_threads=n_threads,
    )
    assert scores.dtype == np.float32
    assert scores.shape == (len(MOTIFS), len(sequences))
    for motif, row in zip(MOTIFS, scores, strict=True):
        np.testing.assert_array_equal(row, _expected(motif, bg_range, mask, sequences.names))


def test_sequences():
    sequences = Sequences(str(DATA / "regions.fa"))
    assert len(sequences) == 43
    # Sorted by name (the FASTA file is not).
    assert sequences.names[0] == "all_lowercase"
    assert sequences.names == sorted(sequences.names)
    lengths = dict(zip(sequences.names, sequences.lengths, strict=True))
    assert [lengths[n] for n in ["long", "odd_a", "odd_b", "odd_c"]] == [
        12_000,
        2_300,
        2_300,
        2_700,
    ]


def test_score_errors(tmp_path):
    sequences = Sequences(str(DATA / "regions.fa"))
    with pytest.raises(ValueError, match="should be at least 2401 bp long"):
        score_motifs(sequences, [str(DATA / "weighted.cb")], bg_padding=1200)
    with pytest.raises(OSError, match="missing.cb"):
        score_motifs(sequences, [str(tmp_path / "missing.cb")])
    (tmp_path / "bad.cb").write_text(">bad\n1 2 3\nx\n")
    with pytest.raises(ValueError, match="Could not read motif file"):
        score_motifs(sequences, [str(tmp_path / "bad.cb")])


def test_rank_motif_scores_breaks_ties_in_permutation_order():
    rng = np.random.default_rng(2)
    scores = np.round(rng.exponential(1.0, 50_000) - 1.0, 1).clip(0).astype(np.float32)
    ranking = rank_motif_scores(scores, motif_id="metacluster_52.4", seed=555)
    # Independent definition: order by descending score, then by position in the permutation.
    permutation = motif_rng("metacluster_52.4", 555).permutation(len(scores))
    position = np.empty(len(scores), dtype=np.int64)
    position[permutation] = np.arange(len(scores))
    expected = np.empty(len(scores), dtype=np.int32)
    expected[np.lexsort((position, -scores))] = np.arange(len(scores))
    assert ranking.dtype == np.int32
    np.testing.assert_array_equal(ranking, expected)


def test_motif_seed():
    # Same values as the blake2b_simd crate (Params::new().hash_length(8)) gives in Rust.
    assert motif_seed("", 0) == 1786884285633530058
    assert motif_seed("metacluster_52.4", 555) == 1482577442759616458
    assert motif_seed("jaspar__MA0130.1", 2**64 - 1) == 7474252878958629642
    assert motif_seed("23abc", 1) != motif_seed("3abc", 12)
    for seed in [-1, 2**64]:
        with pytest.raises(ValueError, match="seed"):
            motif_seed("weighted", seed)


def test_rank_motif_scores_is_reproducible():
    # Fixed values: the rankings may not change between Python processes, versions or machines.
    scores = np.float32([1, 0, 0, 2, 0, 1, 0, 0, 0, 1])
    for motif_id, seed, expected in [
        ("metacluster_52.4", 555, [2, 6, 8, 0, 5, 3, 7, 4, 9, 1]),
        ("jaspar__MA0130.1", 555, [1, 8, 7, 0, 4, 2, 5, 9, 6, 3]),
        ("metacluster_52.4", 556, [3, 6, 7, 0, 5, 1, 9, 8, 4, 2]),
    ]:
        ranking = rank_motif_scores(scores, motif_id, seed)
        assert ranking.dtype == np.int16
        assert ranking.tolist() == expected


def test_rankings_from_scores():
    rng = np.random.default_rng(1)
    scores = np.round(rng.exponential(1.0, size=(20, 5_000)) - 1.0, 1).clip(0).astype(np.float32)
    motif_ids = [f"motif_{i}" for i in range(len(scores))]
    rankings = rankings_from_scores(scores, motif_ids, seed=666, n_threads=4)
    for motif_scores, motif_id, ranking in zip(scores, motif_ids, rankings, strict=True):
        np.testing.assert_array_equal(ranking, rank_motif_scores(motif_scores, motif_id, 666))
    np.testing.assert_array_equal(
        rankings_from_scores(scores, motif_ids, seed=666, transposed=True), rankings.T
    )
    # The ranking of a motif does not depend on its position or on the other motifs.
    order = rng.permutation(len(scores))[:7]
    np.testing.assert_array_equal(
        rankings_from_scores(scores[order], [motif_ids[i] for i in order], seed=666),
        rankings[order],
    )
    # Other seed or motif IDs: other tie-breaking.
    assert not np.array_equal(rankings_from_scores(scores, motif_ids, seed=667), rankings)
    assert not np.array_equal(rankings_from_scores(scores, motif_ids[::-1], seed=666), rankings)
    with pytest.raises(ValueError, match="motif IDs"):
        rankings_from_scores(scores, motif_ids[:-1], seed=666)


def test_read_motif_list(tmp_path):
    (tmp_path / "motifs.txt").write_text("# comment\nweighted.cb\n\njaspar__MA0130.1\n")
    assert read_motif_list(DATA, tmp_path / "motifs.txt") == {
        "weighted": DATA / "weighted.cb",
        "jaspar__MA0130.1": DATA / "jaspar__MA0130.1.cb",
    }
    (tmp_path / "missing.txt").write_text("weighted\nmissing\n")
    with pytest.raises(FileNotFoundError, match="missing"):
        read_motif_list(DATA, tmp_path / "missing.txt")


def test_create_db_command(tmp_path):
    (tmp_path / "motifs.txt").write_text("\n".join(reversed(MOTIFS)) + "\n")
    prefix = tmp_path / "db"
    main(
        [
            "create_db",
            "--fasta",
            str(DATA / "regions.fa"),
            "--motifs_dir",
            str(DATA),
            "--motifs",
            str(tmp_path / "motifs.txt"),
            "--output_prefix",
            str(prefix),
            "--bg_padding",
            str(BG_PADDING),
            "--mask",
            "--seed",
            "123",
            "--threads",
            "2",
        ]
    )
    regions = Sequences(str(DATA / "regions.fa")).names
    expected = np.stack([_expected(m, 10_000, True, regions) for m in MOTIFS])

    table = pf.read_table(f"{prefix}.motifs_vs_regions.scores.feather")
    assert table.column_names == [*MOTIFS, "regions"]
    assert table.column("regions").to_pylist() == regions
    np.testing.assert_array_equal(np.stack([table.column(m).to_numpy() for m in MOTIFS]), expected)

    scores_db = FeatherCisTargetDatabase(f"{prefix}.regions_vs_motifs.scores.feather")
    assert list(scores_db.region_ids) == regions
    scores, motifs, _ = scores_db.load_array(regions)
    assert list(motifs) == MOTIFS
    np.testing.assert_array_equal(scores, expected)

    rankings_db = FeatherCisTargetDatabase(f"{prefix}.regions_vs_motifs.rankings.feather")
    rankings, motifs, _ = rankings_db.load_array(regions)
    assert list(motifs) == MOTIFS
    expected_rankings = np.stack(
        [rank_motif_scores(row, m, 123) for row, m in zip(expected, MOTIFS, strict=True)]
    )
    np.testing.assert_array_equal(rankings, expected_rankings)


def test_create_db_rejects_duplicate_regions(tmp_path):
    fasta = tmp_path / "dup.fa"
    fasta.write_text(">a\n" + "A" * 50 + "\n>a\n" + "C" * 50 + "\n")
    (tmp_path / "motifs.txt").write_text("weighted\n")
    with pytest.raises(ValueError, match="not unique"):
        main(
            [
                "create_db",
                "--fasta",
                str(fasta),
                "--motifs_dir",
                str(DATA),
                "--motifs",
                str(tmp_path / "motifs.txt"),
                "--output_prefix",
                str(tmp_path / "db"),
            ]
        )


@pytest.mark.parametrize("seed", ["-1", str(2**64)])
def test_create_db_rejects_invalid_seed(tmp_path, seed):
    (tmp_path / "motifs.txt").write_text("weighted\n")
    with pytest.raises(ValueError, match="seed"):
        main(
            [
                "create_db",
                "--fasta",
                str(DATA / "regions.fa"),
                "--motifs_dir",
                str(DATA),
                "--motifs",
                str(tmp_path / "motifs.txt"),
                "--output_prefix",
                str(tmp_path / "db"),
                "--seed",
                seed,
            ]
        )
    assert not list(tmp_path.glob("db*"))
