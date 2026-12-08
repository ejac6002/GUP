# test_kmer_uniqueness.py — candidate-first k-mer uniqueness discovery
from pathlib import Path

from genomic_uniquity_pipeline.kmer_uniqueness import (
    run_kmer_uniqueness,
    targets_missing_sequences,
)
from genomic_uniquity_pipeline.legacy_pipeline import PipelineError, read_fasta
from genomic_uniquity_pipeline.pipeline import parse_unique_region_header
from genomic_uniquity_pipeline.tool_output import (
    disable_tool_output_log,
    enable_tool_output_log,
)


def _write_fasta(path: Path, contig: str, sequence: str) -> None:
    path.write_text(f">{contig}\n{sequence}\n", encoding="utf-8")


def test_run_kmer_uniqueness_finds_shared_absent_region(tmp_path: Path) -> None:
    # Shared unique block present in all targets, absent from neighbor.
    unique = "ACGTACGTACGTACGTACGTACGTACGTACG"  # 31 bp
    flanks = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"
    neighbor_body = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"

    targets_dir = tmp_path / "targets"
    neighbors_dir = tmp_path / "neighbors"
    targets_dir.mkdir()
    neighbors_dir.mkdir()

    # 19/20 targets carry the unique block (95%); one target lacks it.
    for index in range(19):
        _write_fasta(
            targets_dir / f"t{index:02d}.fna",
            "chr1",
            flanks + unique + flanks,
        )
    _write_fasta(targets_dir / "t19.fna", "chr1", flanks + flanks + flanks)
    _write_fasta(neighbors_dir / "n0.fna", "chrN", neighbor_body + neighbor_body)

    work = tmp_path / "work"
    target_paths = sorted(targets_dir.glob("*.fna"))
    neighbor_paths = sorted(neighbors_dir.glob("*.fna"))

    progress: list[tuple[int, int]] = []
    log = enable_tool_output_log(tmp_path / "tool_output.log")
    try:
        output = run_kmer_uniqueness(
            target_paths,
            neighbor_paths,
            work,
            k=31,
            min_target_fraction=0.95,
            min_region_length=31,
            representative=target_paths[0].name,
            workers=2,
            on_progress=lambda done, total: progress.append((done, total)),
        )
    finally:
        disable_tool_output_log()

    assert output.is_file()
    records = read_fasta(output)
    assert records
    joined = "".join(record.sequence for record in records)
    assert unique in joined

    contig, start, end = parse_unique_region_header(records[0].description)
    assert contig == "chr1"
    assert start is not None and end is not None
    assert end - start + 1 == len(records[0].sequence)

    stats = (work / "kmer_uniqueness_stats.json").read_text(encoding="utf-8")
    assert '"method": "mup"' in stats
    assert "discovery_target_fraction" in stats
    assert "Marker Uniquity Probability" in stats

    # Continuous scale: neighbors(1) + candidates(1) + targets(20) + merge(1) = 23
    assert progress
    totals = {total for _done, total in progress}
    assert totals == {23}
    dones = [done for done, _total in progress]
    assert dones[0] == 0
    assert dones[-1] == 23
    assert dones == sorted(dones)

    tool_log = log.read_text(encoding="utf-8")
    assert "===== M.U.P. (Marker Uniquity Probability) =====" in tool_log
    assert "MUP neighbor 1/1:" in tool_log
    assert "MUP target 1/20:" in tool_log
    assert "M.U.P. summary:" in tool_log
    assert "mup-stats" in tool_log


def test_run_kmer_uniqueness_rejects_neighbor_shared_kmers(tmp_path: Path) -> None:
    shared = "ACGTACGTACGTACGTACGTACGTACGTACG"
    targets_dir = tmp_path / "targets"
    neighbors_dir = tmp_path / "neighbors"
    targets_dir.mkdir()
    neighbors_dir.mkdir()
    for index in range(5):
        _write_fasta(targets_dir / f"t{index}.fna", "chr1", shared * 4)
    _write_fasta(neighbors_dir / "n0.fna", "chrN", shared * 4)

    try:
        run_kmer_uniqueness(
            sorted(targets_dir.glob("*.fna")),
            sorted(neighbors_dir.glob("*.fna")),
            tmp_path / "work",
            k=31,
            min_target_fraction=0.95,
            min_region_length=31,
        )
    except PipelineError:
        return
    raise AssertionError("expected PipelineError when all k-mers are shared with neighbors")


def test_run_kmer_uniqueness_writes_diagnostics_when_presence_too_strict(
    tmp_path: Path,
) -> None:
    # Unique block present in only 2/10 targets → fails 95% gate but diagnostics
    # should recommend a lower fraction / report max hits.
    unique = "ACGTACGTACGTACGTACGTACGTACGTACG" * 4  # 124 bp
    filler = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT" * 4
    neighbor_body = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG" * 4

    targets_dir = tmp_path / "targets"
    neighbors_dir = tmp_path / "neighbors"
    targets_dir.mkdir()
    neighbors_dir.mkdir()
    for index in range(2):
        _write_fasta(targets_dir / f"t{index:02d}.fna", "chr1", unique)
    for index in range(2, 10):
        _write_fasta(targets_dir / f"t{index:02d}.fna", "chr1", filler)
    _write_fasta(neighbors_dir / "n0.fna", "chrN", neighbor_body)

    work = tmp_path / "work"
    try:
        run_kmer_uniqueness(
            sorted(targets_dir.glob("*.fna")),
            sorted(neighbors_dir.glob("*.fna")),
            work,
            k=31,
            min_target_fraction=0.95,
            min_region_length=100,
            representative="t00.fna",
            workers=2,
        )
    except PipelineError as exc:
        message = str(exc)
        assert "no regions" in message.lower()
        assert "Wrote kmer_uniqueness_stats.json" in message or "stats" in message.lower()
    else:
        raise AssertionError("expected PipelineError for too-strict presence gate")

    stats_path = work / "kmer_uniqueness_stats.json"
    assert stats_path.is_file()
    import json

    stats = json.loads(stats_path.read_text(encoding="utf-8"))
    assert stats["status"] == "no_regions"
    assert stats["diagnostics"]["max_hits"] == 2
    assert stats["suggested_min_target_fraction"] is not None
    assert stats["suggested_min_target_fraction"] <= 0.20


def test_a_neighbor_word_in_the_gap_does_not_swallow_the_unique_island(tmp_path: Path) -> None:
    """A short unique island stays its own region when neighbor sequence sits within max_gap."""
    k = 15
    island_a = "ACGT" * 8  # 32 bp
    island_b = "ATCG" * 8
    neighbor_word = "G" * k
    flank = "T" * 40
    reference = flank + island_a + neighbor_word + island_b + flank

    targets_dir = tmp_path / "targets"
    neighbors_dir = tmp_path / "neighbors"
    targets_dir.mkdir()
    neighbors_dir.mkdir()
    for index in range(4):
        _write_fasta(targets_dir / f"t{index}.fna", "chr1", reference)
    _write_fasta(neighbors_dir / "n0.fna", "chrN", flank + ("G" * 40) + flank)

    output = run_kmer_uniqueness(
        sorted(targets_dir.glob("*.fna")),
        sorted(neighbors_dir.glob("*.fna")),
        tmp_path / "work",
        k=k,
        min_target_fraction=1.0,
        min_region_length=32,
        max_gap=31,
        representative="t0.fna",
        workers=1,
    )
    sequences = [record.sequence for record in read_fasta(output)]
    assert any(island_a in sequence and island_b not in sequence for sequence in sequences)
    assert any(island_b in sequence and island_a not in sequence for sequence in sequences)
    assert all(neighbor_word not in sequence for sequence in sequences)


def test_a_gap_absent_from_neighbors_still_bridges(tmp_path: Path) -> None:
    """max_gap still joins a target-only interruption, such as one substitution."""
    k = 15
    island_a = "ACGT" * 8
    island_b = "ATCG" * 8
    # Shorter than k, so no word in the gap is itself a neighbor word.
    interruption = "AAAA"
    flank = "T" * 40
    reference = flank + island_a + interruption + island_b + flank
    variant = flank + island_a + "CCCC" + island_b + flank

    targets_dir = tmp_path / "targets"
    neighbors_dir = tmp_path / "neighbors"
    targets_dir.mkdir()
    neighbors_dir.mkdir()
    _write_fasta(targets_dir / "t0.fna", "chr1", reference)
    for index in range(1, 4):
        _write_fasta(targets_dir / f"t{index}.fna", "chr1", variant)
    _write_fasta(neighbors_dir / "n0.fna", "chrN", flank + ("G" * 40) + flank)

    output = run_kmer_uniqueness(
        sorted(targets_dir.glob("*.fna")),
        sorted(neighbors_dir.glob("*.fna")),
        tmp_path / "work",
        k=k,
        min_target_fraction=1.0,
        min_region_length=32,
        max_gap=31,
        representative="t0.fna",
        workers=1,
    )
    sequences = [record.sequence for record in read_fasta(output)]
    assert any(island_a in sequence and island_b in sequence for sequence in sequences)


def test_targets_missing_sequences_names_genomes_without_the_region(tmp_path: Path) -> None:
    region = "ACGTACGTACGTACGTACGTACGTACGAAAA"  # 31 bp
    present = tmp_path / "NC_001886.1.fna"
    absent = tmp_path / "AF285170.1.fna"
    present.write_text(
        ">NC_001886.1 Wheat streak mosaic virus isolate Sidney 81, complete genome\n"
        + ("T" * 10) + region + ("T" * 10) + "\n",
        encoding="utf-8",
    )
    absent.write_text(
        ">AF285170.1 Wheat streak mosaic virus isolate El Batan 3, complete genome\n"
        + ("G" * 51) + "\n",
        encoding="utf-8",
    )
    listed = targets_missing_sequences([region], [present, absent], k=31)
    assert listed == ["AF285170.1 (El Batan 3)"]
    assert targets_missing_sequences([region], [present], k=31) == [""]
