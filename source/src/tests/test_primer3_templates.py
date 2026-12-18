# test_primer3_templates.py - flanked Primer3 templates keep the probe in the unique region
from pathlib import Path
from types import SimpleNamespace

from genomic_uniquity_pipeline.cpu_limit import worker_count
from genomic_uniquity_pipeline.legacy_pipeline import (
    FastaRecord,
    boulder_records,
    count_primer3_records,
    count_primer3_tasks,
    internal_excluded_regions,
    primer3_input,
    run_primer3,
    write_fasta,
)
import numpy as np

from genomic_uniquity_pipeline.kmer_uniqueness import (
    ConservationTrack,
    build_shared_site_track,
)
from genomic_uniquity_pipeline.pipeline import (
    primer3_templates, shared_primer_templates, shared_word_floor, virus_panel,
)

CONTIG = "ACGT" * 25 + "GGGGCCCCAAAATTTT" + "TGCA" * 25  # region at 101..116


def _marker(start, end, sequence=None, contig="c1"):
    return SimpleNamespace(
        marker_id=f"{contig}_({start}..{end})", contig=contig, start_pos=start, end_pos=end,
        sequence=sequence if sequence is not None else CONTIG[start - 1:end],
    )


def _reference(tmp_path: Path) -> Path:
    path = tmp_path / "ref.fna"
    write_fasta([FastaRecord("c1", "c1 test", CONTIG)], path)
    return path


def test_flanks_are_added_and_core_offset_recorded(tmp_path):
    [record] = primer3_templates([_marker(101, 116)], _reference(tmp_path), 30)
    assert record.sequence == CONTIG[70:146]
    assert record.description == "c1_(101..116) core=30,16"
    assert record.sequence[30:46] == "GGGGCCCCAAAATTTT"


def test_flanks_are_clipped_at_contig_ends(tmp_path):
    [start, end] = primer3_templates(
        [_marker(5, 20), _marker(len(CONTIG) - 9, len(CONTIG))], _reference(tmp_path), 30,
    )
    assert start.sequence == CONTIG[:50]
    assert start.description.endswith("core=4,16")
    assert end.sequence == CONTIG[-40:]
    assert end.description.endswith("core=30,10")


def test_bare_region_without_flank_or_reference_match(tmp_path):
    reference = _reference(tmp_path)
    moved = _marker(101, 116, sequence="AAAAAAAAAAAAAAAA")
    elsewhere = _marker(101, 116, contig="c9")
    flanked = primer3_templates([moved, elsewhere], reference, 30)
    assert [r.description for r in flanked] == [moved.marker_id, elsewhere.marker_id]
    [plain] = primer3_templates([_marker(101, 116)], reference, 0)
    assert plain.sequence == "GGGGCCCCAAAATTTT"
    assert plain.description == plain.id


def test_internal_excluded_regions():
    assert internal_excluded_regions(30, 16, 76) == "0,30 46,30"
    assert internal_excluded_regions(0, 16, 46) == "16,30"
    assert internal_excluded_regions(30, 10, 40) == "0,30"
    assert internal_excluded_regions(0, 16, 16) == ""


def _primer3_args(assay):
    return SimpleNamespace(
        assay=assay, product_min=10, product_max=200, primers_per_region=4,
        primer_min_tm=58, primer_opt_tm=60, primer_max_tm=62, primer_min_gc=20,
        primer_max_gc=80, primer_min_size=18, primer_opt_size=20, primer_max_size=25,
        probe_min_tm=63, probe_opt_tm=65, probe_max_tm=67,
    )


def test_primer3_input_keeps_probe_in_core_for_qpcr_only(tmp_path):
    fasta = tmp_path / "templates.fasta"
    write_fasta(primer3_templates([_marker(101, 116)], _reference(tmp_path), 30), fasta)

    qpcr = tmp_path / "qpcr.input"
    primer3_input(fasta, qpcr, _primer3_args("qpcr"))
    text = qpcr.read_text()
    assert "SEQUENCE_ID=region_1|c1_(101..116)\n" in text
    assert "SEQUENCE_INTERNAL_EXCLUDED_REGION=0,30 46,30\n" in text
    assert "PRIMER_MIN_SIZE=18\n" in text
    assert "PRIMER_MAX_POLY_X" not in text
    wide = _primer3_args("qpcr")
    wide.product_max = 1000
    primer3_input(fasta, tmp_path / "wide.input", wide)
    wide_text = (tmp_path / "wide.input").read_text()
    assert "PRIMER_PRODUCT_SIZE_RANGE=10-1000\n" in wide_text
    assert "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0\n" in wide_text

    pcr = tmp_path / "pcr.input"
    primer3_input(fasta, pcr, _primer3_args("pcr"))
    assert "SEQUENCE_INTERNAL_EXCLUDED_REGION" not in pcr.read_text()


def test_forced_starts_are_written_for_a_fully_shared_pair(tmp_path):
    sequence = ("A" * 18) + ("C" * 80) + ("G" * 18)
    hits = np.zeros(len(sequence), dtype=np.uint16)
    blocked = np.zeros(len(sequence), dtype=np.uint8)
    hits[0:4] = 4
    hits[98:102] = 4
    track = ConservationTrack({"c1": hits}, 4, 15, {"c1": blocked})
    reference = tmp_path / "ref.fna"
    write_fasta([FastaRecord("c1", "c1", sequence)], reference)
    [record] = shared_primer_templates(
        track, reference,
        product_min=70, product_max=200,
        primer_min_size=18, primer_opt_size=20, primer_max_size=25,
        primer_min_tm=55, primer_opt_tm=60, primer_max_tm=65,
        primer_min_gc=0, primer_max_gc=100,
        probe_min_size=18,
        thermo=lambda _oligo: (60.0, 0.0),
    )
    assert record.sequence == sequence
    assert record.description.startswith("shared|c1:1..116 ")
    assert "core=18,80" in record.description
    assert "force=0,17,115,98" in record.description

    fasta = tmp_path / "templates.fasta"
    write_fasta([record], fasta)
    boulder = tmp_path / "primer3.input"
    shared_args = _primer3_args("qpcr")
    shared_args.product_max = 1000
    primer3_input(fasta, boulder, shared_args)
    text = boulder.read_text()
    assert "SEQUENCE_FORCE_LEFT_START=0\n" in text
    assert "SEQUENCE_FORCE_LEFT_END=17\n" in text
    assert "SEQUENCE_FORCE_RIGHT_START=115\n" in text
    assert "SEQUENCE_FORCE_RIGHT_END=98\n" in text
    assert "SEQUENCE_ID=region_1|shared|c1:1..116\n" in text
    assert "PRIMER_MIN_SIZE=10\n" in text
    assert "PRIMER_MIN_TM=34.0\n" in text
    assert "PRIMER_MAX_POLY_X=8\n" in text
    assert "PRIMER_PRODUCT_SIZE_RANGE=10-1000\n" in text


def _fake_primer3(cmd, *, stdout, stderr, timeout=None, cwd=None, mirror_stdout=True):
    del timeout, cwd, mirror_stdout
    blocks = []
    for record in boulder_records(Path(cmd[-1]).read_text(encoding="utf-8")):
        sequence_id = next(
            line.split("=", 1)[1]
            for line in record.splitlines()
            if line.startswith("SEQUENCE_ID=")
        )
        blocks.append(
            f"SEQUENCE_ID={sequence_id}\n"
            "PRIMER_PAIR_NUM_RETURNED=1\n"
            "PRIMER_LEFT_0_SEQUENCE=AAAA\n"
            "PRIMER_RIGHT_0_SEQUENCE=TTTT\n"
            "PRIMER_LEFT_0_TM=60\n"
            "PRIMER_RIGHT_0_TM=60\n"
            "PRIMER_LEFT_0_GC_PERCENT=50\n"
            "PRIMER_RIGHT_0_GC_PERCENT=50\n"
            "PRIMER_PAIR_0_PRODUCT_SIZE=40\n"
            "PRIMER_PAIR_0_PENALTY=1\n"
            "PRIMER_LEFT_0=0,4\n"
            "PRIMER_RIGHT_0=39,4\n"
            "SEQUENCE_TEMPLATE=AAAA\n"
            "=\n"
        )
    Path(stdout).write_text("".join(blocks), encoding="utf-8")
    Path(stderr).write_text("", encoding="utf-8")


def test_primer3_runs_one_process_per_worker_and_keeps_input_order(tmp_path, monkeypatch):
    calls = []

    def fake(cmd, **kwargs):
        calls.append(Path(cmd[-1]).name)
        _fake_primer3(cmd, **kwargs)

    monkeypatch.setattr("genomic_uniquity_pipeline.legacy_pipeline.run_command", fake)
    fasta = tmp_path / "templates.fasta"
    write_fasta(
        [FastaRecord(f"m{i}", f"m{i}", "ACGTACGTACGTACGTACGT") for i in range(4)],
        fasta,
    )
    args = _primer3_args("pcr")
    args.workers = 3
    args.max_candidates = 10
    progress = []
    primers = run_primer3(
        fasta, tmp_path / "out", args, on_progress=lambda done, total: progress.append((done, total)),
    )
    assert sorted(calls) == ["shard_0.input", "shard_1.input", "shard_2.input"]
    by_id = {primer.candidate_id: primer.template_id for primer in primers}
    assert by_id["P00001"] == "region_1|m0"
    assert by_id["P00002"] == "region_2|m1"
    assert by_id["P00003"] == "region_3|m2"
    assert by_id["P00004"] == "region_4|m3"
    assert progress[-1] == (4, 4)


def test_one_primer3_worker_uses_a_single_process(tmp_path, monkeypatch):
    calls = []

    def fake(cmd, **kwargs):
        calls.append(Path(cmd[-1]).name)
        _fake_primer3(cmd, **kwargs)

    monkeypatch.setattr("genomic_uniquity_pipeline.legacy_pipeline.run_command", fake)
    fasta = tmp_path / "templates.fasta"
    write_fasta([FastaRecord("m0", "m0", "ACGTACGTACGTACGTACGT")], fasta)
    args = _primer3_args("pcr")
    args.workers = 1
    args.max_candidates = 10
    primers = run_primer3(fasta, tmp_path / "out", args)
    assert calls == ["primer3.input"]
    assert [primer.template_id for primer in primers] == ["region_1|m0"]


def test_a_missing_worker_count_uses_the_processor(monkeypatch):
    monkeypatch.setattr("genomic_uniquity_pipeline.cpu_limit.processor_count", lambda: 12)
    assert worker_count({}, "workers") == 12
    assert worker_count({"workers": 0}, "workers") == 12
    assert worker_count({"workers": 3}, "workers", "blast_workers") == 3
    assert worker_count({"blast_workers": 2}, "blast_workers", "workers") == 2


def test_virus_panel_shares_a_word_across_part_of_the_targets():
    assert virus_panel({}) is False
    assert virus_panel({"diversity": "conserved"}) is False
    assert virus_panel({"diversity": "virus"}) is True
    assert shared_word_floor(45, 0.5) == 23
    assert shared_word_floor(0, 0.5) == 1


def test_a_primer_length_scan_finds_sites_a_longer_word_hides(tmp_path):
    left = "AAAACCCCGGGGTTTTAC"
    right = "CCGATCGATCGATCGATT"
    reference = left + ("A" * 40) + right
    other = left + ("C" * 40) + right
    ref_path = tmp_path / "NC_1.fasta"
    other_path = tmp_path / "NC_2.fasta"
    neighbor_path = tmp_path / "neighbor.fasta"
    ref_path.write_text(f">NC_1\n{reference}\n", encoding="utf-8")
    other_path.write_text(f">NC_2\n{other}\n", encoding="utf-8")
    neighbor_path.write_text(f">OYV\n{'G' * len(reference)}\n", encoding="utf-8")

    short = build_shared_site_track(
        ref_path, [ref_path, other_path], [neighbor_path], site_length=18, workers=1,
    )
    long = build_shared_site_track(
        ref_path, [ref_path, other_path], [neighbor_path], site_length=30, workers=1,
    )
    assert short is not None and long is not None
    assert short.shared_runs("NC_1", 18) == [(0, 18), (58, 76)]
    assert long.shared_runs("NC_1", 18) == []

    records = shared_primer_templates(
        short, ref_path,
        product_min=60, product_max=120,
        primer_min_size=18, primer_opt_size=18, primer_max_size=18,
        primer_min_tm=50, primer_opt_tm=60, primer_max_tm=70,
        primer_min_gc=0, primer_max_gc=100,
        probe_min_size=18,
        thermo=lambda _oligo: (60.0, 0.0),
    )
    assert len(records) == 1
    assert records[0].sequence.startswith(left)
    assert records[0].sequence.endswith(right)
    assert "A" * 40 in records[0].sequence


def test_shared_oligo_melting_reports_each_call(tmp_path):
    sequence = "ACGTACGT" * 5
    hits = np.full(len(sequence), 2, dtype=np.uint16)
    blocked = np.zeros(len(sequence), dtype=np.uint8)
    track = ConservationTrack({"c1": hits}, 2, 8, {"c1": blocked})
    reference = tmp_path / "ref.fna"
    write_fasta([FastaRecord("c1", "c1", sequence)], reference)
    seen: list[tuple[int, int]] = []
    calls = {"n": 0}

    def thermo(_oligo: str):
        calls["n"] += 1
        return (60.0, 0.0)

    shared_primer_templates(
        track, reference,
        product_min=70, product_max=200,
        primer_min_size=8, primer_opt_size=8, primer_max_size=8,
        primer_min_tm=55, primer_opt_tm=60, primer_max_tm=65,
        primer_min_gc=0, primer_max_gc=100,
        probe_min_size=8,
        thermo=thermo,
        limit=12,
        cold_pairs=True,
        on_progress=lambda done, total: seen.append((done, total)),
    )
    assert calls["n"] >= 2
    assert seen[0] == (0, calls["n"])
    assert seen[-1] == (calls["n"], calls["n"])
    assert [done for done, _total in seen] == list(range(calls["n"] + 1))


def test_shared_site_scan_reports_each_genome(tmp_path):
    left = "AAAACCCCGGGGTTTTAC"
    right = "CCGATCGATCGATCGATT"
    reference = left + ("A" * 40) + right
    ref_path = tmp_path / "NC_1.fasta"
    other_path = tmp_path / "NC_2.fasta"
    neighbor_path = tmp_path / "neighbor.fasta"
    ref_path.write_text(f">NC_1\n{reference}\n", encoding="utf-8")
    other_path.write_text(f">NC_2\n{left + ('C' * 40) + right}\n", encoding="utf-8")
    neighbor_path.write_text(f">OYV\n{'G' * len(reference)}\n", encoding="utf-8")
    seen: list[tuple[int, int]] = []
    track = build_shared_site_track(
        ref_path, [ref_path, other_path], [neighbor_path],
        site_length=18, workers=1,
        on_progress=lambda done, total: seen.append((done, total)),
    )
    assert track is not None
    assert seen[0][1] == 3
    assert seen[-1] == (3, 3)
    assert [done for done, total in seen if total == 3] == [item[0] for item in seen]


def test_primer3_record_counts_follow_finished_boulder_records(tmp_path):
    path = tmp_path / "primer3.output"
    path.write_bytes(b"SEQUENCE_ID=a\nPRIMER_LEFT_NUM_RETURNED=0\n=\nSEQUENCE_ID=b\n")
    assert count_primer3_tasks(path) == 2
    assert count_primer3_records(path) == 1
    assert count_primer3_records(tmp_path / "missing.output") == 0
