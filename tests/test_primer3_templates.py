# test_primer3_templates.py - flanked Primer3 templates keep the probe in the unique region
from pathlib import Path
from types import SimpleNamespace

from genomic_uniquity_pipeline.legacy_pipeline import (
    FastaRecord,
    count_primer3_records,
    count_primer3_tasks,
    internal_excluded_regions,
    primer3_input,
    write_fasta,
)
from genomic_uniquity_pipeline.pipeline import primer3_templates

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

    pcr = tmp_path / "pcr.input"
    primer3_input(fasta, pcr, _primer3_args("pcr"))
    assert "SEQUENCE_INTERNAL_EXCLUDED_REGION" not in pcr.read_text()


def test_primer3_record_counts_follow_finished_boulder_records(tmp_path):
    path = tmp_path / "primer3.output"
    path.write_bytes(b"SEQUENCE_ID=a\nPRIMER_LEFT_NUM_RETURNED=0\n=\nSEQUENCE_ID=b\n")
    assert count_primer3_tasks(path) == 2
    assert count_primer3_records(path) == 1
    assert count_primer3_records(tmp_path / "missing.output") == 0
