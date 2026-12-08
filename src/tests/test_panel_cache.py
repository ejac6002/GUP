# test_panel_cache.py - reuse M.U.P./GenMap/Primer3/SeqKit when panels are unchanged
from pathlib import Path

from genomic_uniquity_pipeline.legacy_pipeline import AmpliconResult, PrimerSet
from genomic_uniquity_pipeline import pipeline as pipeline
from genomic_uniquity_pipeline.kmer_uniqueness import CONSERVATION_FILE, write_conservation_track


def _base_config(tmp_path, target, neighbor, output, index):
    return {
        "targets": [str(target)],
        "neighbors": [str(neighbor)],
        "output_prefix": str(output),
        "marker_type": "species_specific",
        "reuse_unchanged_panels": True,
        "mappability": {"k": 3, "e": 0, "index": str(index)},
        "filters": {
            "min_length": 4,
            "max_length": 100,
            "gc_range": [0, 1],
            "mappability_threshold": 0.9,
            "max_blast_hits": 10,
        },
        "primer3": {"product_range": [4, 10], "num_return": 1},
        "blast": {
            "neighbor_db": "fixture-db",
            "evalue": 0.001,
            "min_identity": 90,
            "min_query_coverage": 0.8,
        },
        "scoring": {
            "length": {"min": 1, "ideal": 4, "max": 100},
            "gc": {"min": 0, "ideal": 50, "max": 100},
            "weights": {
                "length": 1,
                "gc": 1,
                "mappability": 1,
                "target_presence": 1,
                "blast": 1,
                "neighbor_absence": 1,
            },
        },
        "resources": {
            "threads": 1,
            "workers": 1,
            "target_mismatches": 3,
            "neighbor_mismatches": 4,
        },
        "uniqueness": {"method": "kmer", "k": 31, "min_target_fraction": 0.95},
    }


def _patch_tools(monkeypatch, calls):
    def fake_mup(target_paths, neighbor_paths, work, **_kwargs):
        calls.append("MUP")
        result = Path(work) / "unique_regions.fasta"
        result.write_text(">region_1|contigA:1-4\nACGT\n", encoding="utf-8")
        write_conservation_track(
            Path(target_paths[0]), {}, Path(work) / CONSERVATION_FILE, k=31, n_targets=len(target_paths),
        )
        return result

    def fake_index(fasta_dir, index_path, **_kwargs):
        calls.append("GenMap index")
        index_path.write_text("index", encoding="utf-8")

    def fake_map(index_path, output_dir, k, e, threads, **_kwargs):
        calls.append("GenMap map")
        output_dir = Path(output_dir)
        output_dir.mkdir(exist_ok=True)
        panel = output_dir.parent / "mappability_panel"
        inputs = []
        if panel.is_dir():
            inputs = [
                path for path in sorted(panel.iterdir())
                if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}
            ]
        if not inputs:
            inputs = [Path("contigA.fasta")]
        # Contig IDs match the fixture FASTA headers used by markers/scoring.
        body = "contigA 0 4 1.0\ncontigB 0 4 1.0\n"
        for path in inputs:
            (output_dir / f"{path.stem}.bedgraph").write_text(body, encoding="utf-8")
    def fake_blast(query, database, output_path, threads, evalue, identity, **kwargs):
        calls.append("BLAST")
        query_id = "unknown"
        for line in Path(query).read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                query_id = line[1:].split()[0]
                break
        output_path.write_text(
            f"{query_id}\toff_target\t95\t20\t0\t0\t1\t20\t1\t20\t1e-20\t20\n",
            encoding="utf-8",
        )

    primer = PrimerSet(
        "P00001", "region_1|contigA:1-4",
        "AC", "GT", None, 60.0, 60.0, None, 50.0, 50.0, 4, 1.0, "ACGT",
    )

    def fake_primer3(*args, **kwargs):
        calls.append("Primer3")
        return [primer]

    def fake_test_primers(primers, targets, neighbors, work, args, **kwargs):
        calls.append("SeqKit")
        return [
            AmpliconResult("P00001", "target", "target.fasta", 0, True, (4,), True, "target.out"),
            AmpliconResult("P00001", "target", "target.fasta", 3, True, (4,), True, "target.m3.out"),
            AmpliconResult("P00001", "neighbor", "neighbor.fasta", 4, False, (), False, "neighbor.out"),
        ]

    monkeypatch.setattr(pipeline, "run_kmer_uniqueness", fake_mup)
    monkeypatch.setattr(pipeline, "genmap_index", fake_index)
    monkeypatch.setattr(pipeline, "genmap_mappability", fake_map)
    monkeypatch.setattr(pipeline, "blastn_short", fake_blast)
    monkeypatch.setattr(pipeline, "assert_blast_dbs_exclude_panels", lambda *args, **kwargs: None)
    monkeypatch.setattr(pipeline, "run_primer3", fake_primer3)
    monkeypatch.setattr(pipeline, "test_primers", fake_test_primers)
    monkeypatch.setattr(pipeline, "write_reports", lambda *args, **kwargs: calls.append("reports"))


def test_panel_content_fingerprint_is_order_independent(tmp_path):
    a = tmp_path / "a.fasta"
    b = tmp_path / "b.fasta"
    a.write_text(">a\nAAAA\n", encoding="utf-8")
    b.write_text(">b\nTTTT\n", encoding="utf-8")
    assert pipeline.panel_content_fingerprint([a, b]) == pipeline.panel_content_fingerprint([b, a])


def test_second_run_skips_mup_and_genmap_when_panels_unchanged(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"

    calls = []
    _patch_tools(monkeypatch, calls)
    config = _base_config(tmp_path, target, neighbor, output, index)

    pipeline.run_configured(config)
    assert calls.count("MUP") == 1
    assert calls.count("GenMap map") == 1
    assert calls.count("Primer3") == 1
    assert calls.count("SeqKit") == 1
    assert (output / "upstream_checkpoint.json").is_file()

    calls.clear()
    pipeline.run_configured(config)
    assert "MUP" not in calls
    assert "GenMap map" not in calls
    assert "Primer3" not in calls
    assert "SeqKit" not in calls
    assert "BLAST" in calls
    assert "reports" in calls
    fingerprint = pipeline.load_panel_fingerprint(output)
    assert fingerprint is not None
    assert fingerprint.get("reused_upstream") is True


def test_changed_target_fasta_reruns_mup(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"

    calls = []
    _patch_tools(monkeypatch, calls)
    config = _base_config(tmp_path, target, neighbor, output, index)
    pipeline.run_configured(config)

    target.write_text(">contigA\nACGTACGTAAAA\n", encoding="utf-8")
    calls.clear()
    pipeline.run_configured(config)
    assert calls.count("MUP") == 1
    assert calls.count("GenMap map") == 1
    assert calls.count("Primer3") == 1
    assert calls.count("SeqKit") == 1


def test_changed_primer3_config_reruns_design_but_can_reuse_mup(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"

    calls = []
    _patch_tools(monkeypatch, calls)
    config = _base_config(tmp_path, target, neighbor, output, index)
    pipeline.run_configured(config)

    config = dict(config)
    config["primer3"] = {**config["primer3"], "num_return": 2}
    calls.clear()
    pipeline.run_configured(config)
    assert "MUP" not in calls
    assert "GenMap map" not in calls
    assert calls.count("Primer3") == 1
    assert calls.count("SeqKit") == 1
    assert "BLAST" in calls


def test_incomplete_genmap_cache_is_not_reused(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"

    calls = []
    _patch_tools(monkeypatch, calls)
    config = _base_config(tmp_path, target, neighbor, output, index)
    pipeline.run_configured(config)

    # Simulate an interrupted GenMap: drop the complete marker and one bedGraph.
    marker = output / "mappability" / ".genmap_complete"
    assert marker.is_file()
    marker.unlink()
    bedgraphs = list((output / "mappability").glob("*.bedgraph"))
    assert len(bedgraphs) >= 2
    bedgraphs[0].unlink()

    calls.clear()
    pipeline.run_configured(config)
    assert "MUP" not in calls  # uniqueness still reusable
    assert calls.count("GenMap map") == 1  # GenMap must rebuild
    assert (output / "mappability" / ".genmap_complete").is_file()


def test_fingerprint_written_after_mup_allows_reuse_without_genmap(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"

    calls = []
    _patch_tools(monkeypatch, calls)

    def boom_genmap(*_args, **_kwargs):
        calls.append("GenMap index")
        raise RuntimeError("simulated GenMap crash")

    monkeypatch.setattr(pipeline, "genmap_index", boom_genmap)
    config = _base_config(tmp_path, target, neighbor, output, index)
    try:
        pipeline.run_configured(config)
    except RuntimeError as exc:
        assert "simulated GenMap crash" in str(exc)
    else:
        raise AssertionError("expected GenMap crash")

    fingerprint = pipeline.load_panel_fingerprint(output)
    assert fingerprint is not None
    assert fingerprint.get("reused_uniqueness") is False
    assert fingerprint.get("reused_genmap") is False
    assert (output / "unique_regions.fasta").is_file()

    # Restore working GenMap and rerun — MUP should be skipped.
    _patch_tools(monkeypatch, calls)
    calls.clear()
    pipeline.run_configured(config)
    assert "MUP" not in calls
    assert calls.count("GenMap map") == 1


def test_guppy_chooses_regions_and_reuse_keeps_the_choice(monkeypatch, tmp_path):
    import csv
    import random as stdlib_random
    from genomic_uniquity_pipeline import guppy, training_log

    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"

    stdlib_random.seed(4)
    log_rows = []
    for i in range(60):
        m = stdlib_random.random()
        log_rows.append({
            "candidate_id": f"P{i}", "template_id": f"region_{i}|c_({i}..{i + 99})",
            "start_pos": i, "end_pos": i + 99, "sequence": "GGCCATGC" * 12,
            "mappability_mean": m, "mup_conservation_pct": 95.0, "left_tm": 60.0,
            "right_tm": 61.0, "left_gc": 55.0, "right_gc": 60.0, "penalty": stdlib_random.random(),
            "amplicon_length": 150, "template_gc_content": 0.6, "test_errors": 0, "pass": m > 0.5,
        })
    log, model = tmp_path / "log.tsv", tmp_path / "guppy.joblib"
    training_log.append_training_rows(log, log_rows, run_id="r", fingerprint="f", target_label="l")
    assert guppy.train(log, model)["saved"]

    calls, reported = [], []
    _patch_tools(monkeypatch, calls)
    designed = [
        PrimerSet(f"P0000{r}", f"region_{r}|contigA:1-4", "AC", "GT", None,
                  60.0, 60.0, None, 50.0, 50.0, 4, float(r), "ACGT")
        for r in (1, 2, 3)
    ]

    def fake_primer3(*args, select=None, **kwargs):
        calls.append("Primer3")
        return select(list(designed))

    monkeypatch.setattr(pipeline, "run_primer3", fake_primer3)
    monkeypatch.setattr(
        pipeline, "write_reports", lambda rows, *a, **k: reported.append([dict(r) for r in rows]),
    )
    config = _base_config(tmp_path, target, neighbor, output, tmp_path / "genmap.index")
    config["resources"]["max_candidates"] = 1
    config["guppy"] = {"enabled": True, "model": str(model), "explore_regions": 1, "explore_seed": 5}

    pipeline.run_configured(config)
    with (output / "region_selection.tsv").open(newline="") as fh:
        selection_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert sorted(r["selected_by"] for r in selection_rows) == ["explore", "guppy", "not tested"]
    assert all(r["guppy_score"] for r in selection_rows)
    first = {r["template_id"]: (r["selected_by"], r["guppy_score"]) for r in reported[-1]}
    assert sorted(m for m, _ in first.values()) == ["explore", "guppy"]
    assert all(score != "" for _, score in first.values())

    calls.clear()
    pipeline.run_configured(config)
    assert "Primer3" not in calls and "SeqKit" not in calls
    second = {r["template_id"]: (r["selected_by"], r["guppy_score"]) for r in reported[-1]}
    assert second == first
