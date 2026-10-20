# test_fragmented_targets.py - drafts in too many contigs are left out of SeqKit sensitivity
import json
from pathlib import Path

import pytest

import genomic_uniquity_pipeline.legacy_pipeline as legacy
from genomic_uniquity_pipeline.pipeline import split_fragmented_targets, validate_config


def _assembly(tmp_path: Path, name: str, contigs: int) -> Path:
    path = tmp_path / name
    path.write_text("".join(f">c{i}\nACGTACGT\n" for i in range(contigs)), encoding="utf-8")
    return path


def test_split_keeps_assemblies_at_or_below_the_limit(tmp_path):
    complete = _assembly(tmp_path, "complete.fna", 1)
    at_limit = _assembly(tmp_path, "at_limit.fna", 5)
    draft = _assembly(tmp_path, "draft.fna", 6)

    scored, skipped = split_fragmented_targets([complete, at_limit, draft], 5)

    assert scored == [complete, at_limit]
    assert skipped == [{"file": "draft.fna", "path": str(draft), "contigs": 6}]


@pytest.mark.parametrize("limit", [0, None])
def test_zero_or_missing_limit_scores_every_target(tmp_path, limit):
    paths = [_assembly(tmp_path, "a.fna", 1), _assembly(tmp_path, "b.fna", 900)]
    assert split_fragmented_targets(paths, limit) == (paths, [])


def _config(**filters):
    return {
        "targets": ["t"], "neighbors": ["n"], "output_prefix": "o",
        "mappability": {"k": 25, "e": 2, "index": "i"},
        "filters": {"min_length": 100, "max_length": 1000, "gc_range": [55, 80], **filters},
        "scoring": {"length": {}, "gc": {}, "weights": {}},
        "blast": {"enabled": False},
    }


@pytest.mark.parametrize("bad", [-1, 2.5, "100", True])
def test_validate_rejects_bad_contig_limit(bad):
    with pytest.raises(ValueError, match="max_scored_target_contigs"):
        validate_config(_config(max_scored_target_contigs=bad))


def test_validate_accepts_contig_limit():
    validate_config(_config(max_scored_target_contigs=100))
    validate_config(_config(max_scored_target_contigs=0))


def test_report_lists_unscored_fragmented_targets(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    fragmented = [{"file": "small.fna", "path": "/x/small.fna", "contigs": 150},
                  {"file": "big.fna", "path": "/x/big.fna", "contigs": 600}]

    legacy.write_reports([], [], out, fragmented_targets=fragmented,
                         max_scored_target_contigs=100)

    payload = json.loads((out / "results.json").read_text(encoding="utf-8"))
    assert payload["unscored_fragmented_targets"] == fragmented
    tsv = (out / "fragmented_targets.tsv").read_text(encoding="utf-8").splitlines()
    assert tsv == ["file\tcontigs", "big.fna\t600", "small.fna\t150"]
    page = (out / "results.html").read_text(encoding="utf-8")
    assert "Fragmented targets not scored by SeqKit (2)" in page
    assert "more than 100 contigs" in page
