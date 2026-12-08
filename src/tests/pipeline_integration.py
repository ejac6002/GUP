# pipeline_integration.py - adapts pipeline for test data and results
from pathlib import Path

from genomic_uniquity_pipeline.legacy_pipeline import AmpliconResult, PrimerSet
from genomic_uniquity_pipeline import pipeline as pipeline
from genomic_uniquity_pipeline.kmer_uniqueness import CONSERVATION_FILE, write_conservation_track


def test_configured_workflow_connects_stages(monkeypatch, tmp_path):
    target = tmp_path / "target.fasta"
    neighbor = tmp_path / "neighbor.fasta"
    target.write_text(">contigA\nACGTACGT\n", encoding="utf-8")
    neighbor.write_text(">contigB\nTTTTTTTT\n", encoding="utf-8")
    output = tmp_path / "run"
    index = tmp_path / "genmap.index"
    calls = []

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
        body = "contigA 0 4 1.0\ncontigB 0 4 1.0\n"
        for path in inputs:
            (output_dir / f"{path.stem}.bedgraph").write_text(body, encoding="utf-8")

    def fake_blast(query, database, output_path, threads, evalue, identity, **_kwargs):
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
        "AC", "GT", None, 60.0, 60.0,
        None, 50.0, 50.0, 4, 1.0, "ACGT",
    )

    monkeypatch.setattr(pipeline, "run_kmer_uniqueness", fake_mup)
    monkeypatch.setattr(pipeline, "genmap_index", fake_index)
    monkeypatch.setattr(pipeline, "genmap_mappability", fake_map)
    monkeypatch.setattr(pipeline, "blastn_short", fake_blast)
    monkeypatch.setattr(pipeline, "assert_blast_dbs_exclude_panels", lambda *args, **kwargs: None)
    monkeypatch.setattr(pipeline, "run_primer3", lambda *args, **kwargs: [primer])
    monkeypatch.setattr(
        pipeline,
        "test_primers",
        lambda primers, targets, neighbors, work, args, **kwargs: [
            AmpliconResult("P00001", "target", "target.fasta", 0, True, (4,), True, "target.out"),
            AmpliconResult("P00001", "target", "target.fasta", 3, True, (4,), True, "target.m3.out"),
            AmpliconResult("P00001", "neighbor", "neighbor.fasta", 4, False, (), False, "neighbor.out"),
        ],
    )
    monkeypatch.setattr(pipeline, "write_reports", lambda *args, **kwargs: calls.append("reports"))

    config = {
        "targets": [str(target)],
        "neighbors": [str(neighbor)],
        "output_prefix": str(output),
        "marker_type": "species_specific",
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

    result = pipeline.run_configured(config)

    assert result["markers"] == 1
    assert result["primers"] == 1
    assert calls == ["MUP", "GenMap index", "GenMap map", "BLAST", "reports"]
    assert (output / "markers.json").exists()
    assert (output / "presence_matrix.tsv").read_text(encoding="utf-8").count("P00001") == 3

    calls.clear()
    skipped = tmp_path / "run-genmap-off"
    config["output_prefix"] = str(skipped)
    config["mappability"] = {**config["mappability"], "enabled": False}
    config["filters"]["mappability_threshold"] = 0.99
    skipped_result = pipeline.run_configured(config)
    assert skipped_result["markers"] == 1
    assert "GenMap index" not in calls
    assert "GenMap map" not in calls
    assert calls == ["MUP", "BLAST", "reports"]
