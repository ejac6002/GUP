# test_identity_check.py - NCBI ANI identity decides how panel genomes are scored
import json
from pathlib import Path
from types import SimpleNamespace

import genomic_uniquity_pipeline.identity_check as identity_check
import genomic_uniquity_pipeline.legacy_pipeline as legacy
from genomic_uniquity_pipeline.identity_check import (
    accession_from_path,
    classify_panels,
    fetch_identity_reports,
)

SPECIES = "Clavibacter michiganensis"


def _report(status, species, ani):
    return {"found": True, "taxonomy_check_status": status,
            "best_match_species": species, "best_match_ani": ani}


def _genome(tmp_path: Path, name: str) -> Path:
    path = tmp_path / name
    path.write_text(">x\nACGT\n", encoding="utf-8")
    return path


def test_accession_from_filename():
    assert accession_from_path(Path("GCF_059725325.1_ASM5972532v1_genomic.fna")) == "GCF_059725325.1"
    assert accession_from_path(Path("GCA_032917495.1_x.fna")) == "GCA_032917495.1"
    assert accession_from_path(Path("my_isolate.fasta")) is None


def test_classification_rules(tmp_path):
    t_ok = _genome(tmp_path, "GCF_000000001.1_a.fna")
    t_other = _genome(tmp_path, "GCF_000000002.1_b.fna")
    t_failed = _genome(tmp_path, "GCF_000000003.1_c.fna")
    t_local = _genome(tmp_path, "isolate7.fasta")
    n_ok = _genome(tmp_path, "GCF_000000011.1_d.fna")
    n_same = _genome(tmp_path, "GCF_000000012.1_e.fna")
    n_inconclusive = _genome(tmp_path, "GCF_000000013.1_f.fna")
    n_borderline = _genome(tmp_path, "GCF_000000014.1_g.fna")
    n_no_report = _genome(tmp_path, "GCF_000000015.1_h.fna")
    n_novel = _genome(tmp_path, "GCF_000000016.1_i.fna")
    reports = {
        "GCF_000000001.1": _report("OK", SPECIES, 99.9),
        "GCF_000000002.1": _report("OK", "Clavibacter sepedonicus", 99.5),
        "GCF_000000003.1": _report("Failed", "Clavibacter nebraskensis", 97.0),
        "GCF_000000011.1": _report("OK", "Clavibacter nebraskensis", 99.9),
        "GCF_000000012.1": _report("OK", SPECIES, 98.7),
        "GCF_000000013.1": _report("Inconclusive", SPECIES, 96.5),
        "GCF_000000014.1": _report("OK", SPECIES, 95.12),
        "GCF_000000015.1": {"found": False},
        # Low ANI to another species: still clearly not the target, so a neighbor.
        "GCF_000000016.1": _report("OK", "Clavibacter zhangzhiyongii", 90.76),
    }

    panel = classify_panels(
        [t_ok, t_other, t_failed, t_local],
        [n_ok, n_same, n_inconclusive, n_borderline, n_no_report, n_novel],
        reports, "Clavibacter michiganensis subsp. michiganensis", 96.0,
    )

    assert panel.targets == [t_ok, t_local, n_same]
    assert panel.neighbors == [t_other, n_ok, n_no_report, n_novel]
    assert {g.path for g in panel.reclassified} == {t_other, n_same}
    assert {g.path for g in panel.excluded} == {t_failed, n_inconclusive, n_borderline}
    assert {g.path for g in panel.unchecked} == {t_local, n_no_report}
    reasons = {g.path: g.reason for g in panel.genomes}
    assert "borderline ANI" in reasons[n_borderline]
    assert reasons[t_failed] == "taxonomy check Failed"
    key = panel.cache_key()
    assert key["excluded"] == sorted(p.name for p in (t_failed, n_inconclusive, n_borderline))
    assert key["reclassified"] == sorted([f"{t_other.name}:neighbor", f"{n_same.name}:target"])


def test_type_strain_below_threshold_uses_submitted_species(tmp_path):
    # NCPPB 2581, C. nebraskensis type strain: NCBI's nearest *other* type is
    # C. michiganensis at 95.12%, flagged below_threshold_mismatch.
    nebraskensis = _genome(tmp_path, "GCF_000355695.1_ASM35569v1_genomic.fna")
    stray_target = _genome(tmp_path, "GCF_000000021.1_x.fna")
    reports = {
        "GCF_000355695.1": {
            **_report("OK", SPECIES, 95.12),
            "match_status": "below_threshold_mismatch",
            "submitted_species": "Clavibacter nebraskensis",
        },
        "GCF_000000021.1": {
            **_report("OK", "Clavibacter capsici", 94.0),
            "match_status": "below_threshold_match",
            "submitted_species": "Clavibacter michiganensis",
        },
    }

    panel = classify_panels([stray_target], [nebraskensis], reports, SPECIES, 96.0)

    assert panel.neighbors == [nebraskensis]
    assert panel.targets == [stray_target]
    assert panel.excluded == []
    genome = next(g for g in panel.genomes if g.path == nebraskensis)
    assert genome.species == "Clavibacter nebraskensis"
    assert genome.ani is None
    assert "nearest other species Clavibacter michiganensis at 95.12%" in genome.reason


def test_genus_target_scores_every_species_in_the_genus(tmp_path):
    michiganensis = _genome(tmp_path, "GCF_000000031.1_a.fna")
    low_ani_same_genus = _genome(tmp_path, "GCF_000000032.1_b.fna")
    type_strain = _genome(tmp_path, "GCF_000000033.1_c.fna")
    failed = _genome(tmp_path, "GCF_000000034.1_d.fna")
    failed_other_genus = _genome(tmp_path, "GCF_000000035.1_d.fna")
    genus_disagreement = _genome(tmp_path, "GCF_000000036.1_d.fna")
    other_genus = _genome(tmp_path, "GCF_000000041.1_e.fna")
    inconclusive_neighbor = _genome(tmp_path, "GCF_000000042.1_f.fna")
    reports = {
        "GCF_000000031.1": _report("OK", SPECIES, 99.9),
        "GCF_000000032.1": _report("OK", "Clavibacter nebraskensis", 90.1),
        "GCF_000000033.1": {
            **_report("OK", SPECIES, 95.12),
            "match_status": "below_threshold_mismatch",
            "submitted_species": "Clavibacter sepedonicus",
        },
        "GCF_000000034.1": {**_report("Failed", "Clavibacter capsici", 97.0),
                            "submitted_species": "Clavibacter michiganensis"},
        "GCF_000000035.1": {**_report("Failed", "Curtobacterium flaccumfaciens", 98.0),
                            "submitted_species": "Curtobacterium sp."},
        "GCF_000000036.1": {**_report("Inconclusive", "Curtobacterium pusillum", 85.0),
                            "submitted_species": "Clavibacter michiganensis"},
        "GCF_000000041.1": _report("OK", "Rathayibacter tritici", 99.0),
        "GCF_000000042.1": {**_report("Inconclusive", "Curtobacterium pusillum", 95.4),
                            "submitted_species": "Curtobacterium flaccumfaciens"},
    }

    panel = classify_panels(
        [michiganensis, low_ani_same_genus, type_strain, failed, failed_other_genus,
         genus_disagreement],
        [other_genus, inconclusive_neighbor],
        reports, "Clavibacter", 96.0,
    )

    assert panel.targets == [michiganensis, low_ani_same_genus, type_strain, failed]
    assert panel.neighbors == [failed_other_genus, other_genus, inconclusive_neighbor]
    assert [g.path for g in panel.excluded] == [genus_disagreement]
    assert [g.path for g in panel.reclassified] == [failed_other_genus]
    reasons = {g.path: g.reason for g in panel.genomes}
    assert reasons[inconclusive_neighbor] == \
        "taxonomy check Inconclusive, but genus Curtobacterium is certain"
    assert "disagree on genus Clavibacter" in reasons[genus_disagreement]
    assert "ANI" not in panel.summary().split(":")[0]


def test_species_target_still_excludes_failed_and_inconclusive(tmp_path):
    inconclusive = _genome(tmp_path, "GCF_000000051.1_a.fna")
    panel = classify_panels(
        [inconclusive], [],
        {"GCF_000000051.1": {**_report("Inconclusive", SPECIES, 96.5),
                             "submitted_species": SPECIES}},
        SPECIES, 96.0,
    )
    assert [g.path for g in panel.excluded] == [inconclusive]


def test_cache_entries_without_match_status_are_refetched(tmp_path, monkeypatch):
    cache = tmp_path / "ncbi_identity.json"
    old_entry = {"found": True, "taxonomy_check_status": "OK",
                 "best_match_species": SPECIES, "best_match_ani": 95.12}
    cache.write_text(json.dumps({"GCF_000355695.1": old_entry}), encoding="utf-8")
    requested: list[list[str]] = []

    def fake_request(batch):
        requested.append(list(batch))
        return [{"accession": "GCF_000355695.1", "average_nucleotide_identity": {
            "taxonomy_check_status": "OK", "match_status": "below_threshold_mismatch",
            "submitted_species": "Clavibacter nebraskensis",
            "best_ani_match": {"organism_name": SPECIES, "ani": 95.12},
        }}]

    monkeypatch.setattr(identity_check, "_request_reports", fake_request)
    reports = fetch_identity_reports(["GCF_000355695.1"], cache)

    assert requested == [["GCF_000355695.1"]]
    assert reports["GCF_000355695.1"]["match_status"] == "below_threshold_mismatch"


def test_fetch_uses_cache_and_only_requests_missing(tmp_path, monkeypatch):
    cache = tmp_path / "ncbi_identity.json"
    cache.write_text(json.dumps({"GCF_000000001.1": {**_report("OK", SPECIES, 99.9),
                                                     "match_status": "species_match"}}),
                     encoding="utf-8")
    requested: list[list[str]] = []

    def fake_request(batch):
        requested.append(list(batch))
        return [{
            "accession": "GCF_000000002.1",
            "paired_accession": "GCA_000000002.1",
            "average_nucleotide_identity": {
                "taxonomy_check_status": "OK",
                "best_ani_match": {"organism_name": "Clavibacter sepedonicus", "ani": 99.4},
            },
        }]

    monkeypatch.setattr(identity_check, "_request_reports", fake_request)
    reports = fetch_identity_reports(
        ["GCF_000000001.1", "GCF_000000002.1", "GCF_000000009.1"], cache,
    )

    assert requested == [["GCF_000000002.1", "GCF_000000009.1"]]
    assert reports["GCF_000000002.1"]["best_match_species"] == "Clavibacter sepedonicus"
    assert reports["GCF_000000009.1"]["found"] is False
    saved = json.loads(cache.read_text(encoding="utf-8"))
    assert set(saved) == {"GCF_000000001.1", "GCF_000000002.1", "GCF_000000009.1"}

    requested.clear()
    fetch_identity_reports(["GCF_000000001.1", "GCF_000000002.1", "GCF_000000009.1"], cache)
    assert requested == []


def test_network_failure_leaves_genomes_unchecked(tmp_path, monkeypatch):
    def boom(_batch):
        raise OSError("offline")

    monkeypatch.setattr(identity_check, "_request_reports", boom)
    cache = tmp_path / "ncbi_identity.json"
    assert fetch_identity_reports(["GCF_000000001.1"], cache) == {}
    assert not cache.exists()
    genome = _genome(tmp_path, "GCF_000000001.1_a.fna")
    panel = classify_panels([genome], [], {}, SPECIES, 96.0)
    assert panel.targets == [genome]
    assert panel.unchecked[0].reason == "not checked: NCBI unavailable"


def test_reclassified_neighbor_counts_toward_sensitivity(tmp_path, monkeypatch):
    t1 = _genome(tmp_path, "GCF_000000001.1_a.fna")
    t_failed = _genome(tmp_path, "GCF_000000002.1_b.fna")
    n_real = _genome(tmp_path, "GCF_000000011.1_c.fna")
    n_mislabeled = _genome(tmp_path, "GCF_000000012.1_d.fna")
    panel = classify_panels(
        [t1, t_failed], [n_real, n_mislabeled],
        {
            "GCF_000000001.1": _report("OK", SPECIES, 99.9),
            "GCF_000000002.1": _report("Failed", None, None),
            "GCF_000000011.1": _report("OK", "Clavibacter nebraskensis", 99.9),
            "GCF_000000012.1": _report("OK", SPECIES, 99.0),
        },
        SPECIES, 96.0,
    )
    amplifies = {t1.name, n_mislabeled.name}
    calls: list[tuple[str, str]] = []

    def fake_test_one(task):
        primer, panel_name, assembly, levels, _out, _timeout = task
        calls.append((panel_name, assembly.name))
        hit = assembly.name in amplifies
        return [
            legacy.AmpliconResult(primer.candidate_id, panel_name, assembly.name, level,
                                  hit, (120,) if hit else (), hit, "out.tsv")
            for level in levels
        ]

    monkeypatch.setattr(legacy, "test_one", fake_test_one)
    primer = legacy.PrimerSet(
        candidate_id="P1", template_id="t", left="ACGTACGTACGTACGTAC", right="TGCATGCATGCATGCATG",
        internal=None, left_tm=60.0, right_tm=60.0, internal_tm=None, left_gc=50.0,
        right_gc=50.0, product_size=120, penalty=0.1, template_sequence="A" * 200,
    )
    args = SimpleNamespace(
        target_mismatches=3, neighbor_mismatches=4, min_target_sensitivity=1.0,
        amplicon_timeout=30, workers=1, priority_workers=0,
        priority_cpu_pause_percent=100, cpu_pause_percent=100,
    )

    tests = legacy.test_primers([primer], panel.targets, panel.neighbors, tmp_path, args)
    [row] = legacy.evaluate([primer], tests, panel.targets, panel.neighbors, args)

    assert t_failed.name not in {name for _, name in calls}
    assert ("target", n_mislabeled.name) in calls
    assert row["tolerant_sensitivity"] == 1.0
    assert row["off_target_count"] == 0
    assert row["pass"] is True


def test_report_lists_reclassified_and_excluded(tmp_path):
    t1 = _genome(tmp_path, "GCF_000000001.1_a.fna")
    n_failed = _genome(tmp_path, "GCF_000000011.1_c.fna")
    panel = classify_panels(
        [t1], [n_failed],
        {"GCF_000000001.1": _report("OK", SPECIES, 99.9),
         "GCF_000000011.1": _report("Failed", "Clavibacter nebraskensis", 90.0)},
        SPECIES, 96.0,
    )
    out = tmp_path / "out"
    out.mkdir()
    legacy.write_reports([], [], out, target_paths=panel.targets,
                         neighbor_paths=panel.neighbors, identity_check=panel.to_dict())

    payload = json.loads((out / "results.json").read_text(encoding="utf-8"))
    assert payload["identity_check"]["excluded"][0]["accession"] == "GCF_000000011.1"
    tsv = (out / "excluded_panel.tsv").read_text(encoding="utf-8").splitlines()
    assert tsv[0].split("\t") == ["file", "accession", "folder", "scored_as", "status",
                                  "species", "ani", "checked_locally", "local_species",
                                  "local_ani", "local_af", "local_reference", "reason"]
    assert "GCF_000000011.1\tneighbor\texcluded\tFailed" in tsv[1]
    page = (out / "results.html").read_text(encoding="utf-8")
    assert "Panel identity check (NCBI ANI)" in page
    assert "taxonomy check Failed" in page
