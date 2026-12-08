# test_unique_region_parser.py - unique_regions.fasta header parsing
import pytest

from genomic_uniquity_pipeline.legacy_pipeline import FastaRecord, PipelineError
from genomic_uniquity_pipeline.pipeline import (
    parse_unique_region_header,
    parse_unique_regions,
    validate_config,
)


def write_fasta(path, records):
    path.write_text(
        "".join(f">{name}\n{sequence}\n" for name, sequence in records),
        encoding="utf-8",
    )


def test_parse_coordinate_bearing_header(tmp_path):
    output = tmp_path / "unique.fasta"
    write_fasta(output, [("region_1|contigA:4-9", "ACGTAC")])

    assert parse_unique_region_header("region_1|contigA:4-9") == ("contigA", 4, 9)
    marker = parse_unique_regions(output, genome_name="target")[0]
    assert (marker.contig, marker.start_pos, marker.end_pos) == ("contigA", 4, 9)


def test_parse_parenthesized_coordinate_header():
    assert parse_unique_region_header("NC_117090.1(283..402)    0") == (
        "NC_117090.1",
        283,
        402,
    )


def test_recover_exact_coordinates_from_synthetic_target(tmp_path):
    reference = tmp_path / "target.fasta"
    output = tmp_path / "unique.fasta"
    write_fasta(reference, [("target_contig", "TTTACGTACGGG")])
    write_fasta(output, [("region_without_coordinates", "ACGTAC")])

    markers = parse_unique_regions(
        output,
        reference_records=(
            FastaRecord("target_contig", "target_contig", "TTTACGTACGGG"),
        ),
    )

    assert (markers[0].contig, markers[0].start_pos, markers[0].end_pos) == (
        "target_contig",
        4,
        9,
    )
    assert markers[0].length_bp == 6


def test_exact_coordinate_recovery_rejects_ambiguous_match(tmp_path):
    output = tmp_path / "unique.fasta"
    write_fasta(output, [("region_without_coordinates", "ACGT")])
    reference = FastaRecord("target_contig", "target_contig", "ACGTACGT")

    with pytest.raises(PipelineError, match="ambiguous exact coordinates"):
        parse_unique_regions(output, reference_records=(reference,))


def test_config_validation_rejects_reversed_length_range():
    config = {
        "targets": ["targets"],
        "neighbors": ["neighbors"],
        "output_prefix": "results",
        "mappability": {"k": 25, "e": 2, "index": "index"},
        "filters": {
            "min_length": 500,
            "max_length": 100,
            "gc_range": [0.3, 0.7],
        },
        "scoring": {"length": {}, "gc": {}, "weights": {}},
        "blast": {"broader_db": "fixture-db"},
    }

    with pytest.raises(ValueError, match="min_length"):
        validate_config(config)
