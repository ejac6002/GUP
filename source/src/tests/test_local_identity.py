import json
import shutil
import subprocess
import urllib.error
from pathlib import Path

import pytest

from genomic_uniquity_pipeline import identity_check as ic
from genomic_uniquity_pipeline import legacy_pipeline as legacy
from genomic_uniquity_pipeline import local_identity as li
from genomic_uniquity_pipeline.identity_check import GenomeIdentity, PanelIdentity
from genomic_uniquity_pipeline.pipeline import validate_config


def _http(code):
    return urllib.error.HTTPError("https://x", code, "err", {}, None)


def test_retry_recovers_from_temporary_errors():
    calls, waits = [], []
    failures = [_http(503), urllib.error.URLError("reset")]

    def request(batch):
        calls.append(list(batch))
        if failures:
            raise failures.pop(0)
        return [{"accession": "GCF_1.1"}]

    assert ic.request_reports_with_retry(["GCF_1.1"], sleep=waits.append, request=request) == [
        {"accession": "GCF_1.1"}
    ]
    assert len(calls) == 3 and waits == [2.0, 4.0]


def test_retry_gives_up_after_last_delay_and_skips_permanent_errors():
    waits = []
    with pytest.raises(urllib.error.HTTPError):
        ic.request_reports_with_retry(
            ["a"], sleep=waits.append, request=lambda b: (_ for _ in ()).throw(_http(429)),
        )
    assert waits == list(ic.RETRY_DELAYS)
    waits.clear()
    with pytest.raises(urllib.error.HTTPError):
        ic.request_reports_with_retry(
            ["a"], sleep=waits.append, request=lambda b: (_ for _ in ()).throw(_http(400)),
        )
    assert waits == []


def test_fetch_identity_reports_retries_before_marking_unchecked(tmp_path, monkeypatch):
    attempts = []

    def flaky(batch):
        attempts.append(1)
        if len(attempts) == 1:
            raise TimeoutError("slow")
        return [{"accession": "GCF_000000001.1",
                 "average_nucleotide_identity": {"taxonomy_check_status": "OK"}}]

    monkeypatch.setattr(ic, "_request_reports", flaky)
    monkeypatch.setattr(ic.time, "sleep", lambda s: None)
    reports = ic.fetch_identity_reports(["GCF_000000001.1"], tmp_path / "cache.json")
    assert reports["GCF_000000001.1"]["found"] is True
    assert len(attempts) == 2


def _genome(name, folder, status, species, scored_as, reason="r", ani=None):
    return GenomeIdentity(Path(f"/panel/{name}"), folder, name[:15], status, species, ani,
                          scored_as, reason)


def _panel(target="Clavibacter", min_ani=96.0):
    return PanelIdentity((
        _genome("GCF_000000001.1_a.fna", "target", "OK", "Clavibacter michiganensis", "target"),
        _genome("GCA_000000002.1_b.fna", "target", "OK", "Clavibacter michiganensis", "target"),
        _genome("GCF_000000003.1_c.fna", "neighbor", "OK", "Curtobacterium flaccumfaciens", "neighbor"),
        _genome("GCA_000000004.1_d.fna", "target", "Failed", None, None, "genus disagreement"),
        _genome("unnamed_e.fna", "target", None, None, "target", "not checked: no NCBI accession"),
        _genome("GCA_000000006.1_f.fna", "neighbor", "Inconclusive", None, None, "no species"),
    ), target, min_ani)


def test_pick_references_uses_confirmed_genomes_refseq_first():
    refs = li.pick_references(_panel().genomes, per_species=1)
    assert {p.name: s for p, s in refs.items()} == {
        "GCF_000000001.1_a.fna": "Clavibacter michiganensis",
        "GCF_000000003.1_c.fna": "Curtobacterium flaccumfaciens",
    }


def test_best_hits_needs_alignment_fraction_and_takes_highest_ani():
    refs = {Path("/r/a"): "Clavibacter michiganensis", Path("/r/b"): "Curtobacterium sp"}
    hits = [
        {"ref": "/r/a", "query": "/q/1", "ani": 97.0, "af_query": 80.0, "af_ref": 80.0},
        {"ref": "/r/b", "query": "/q/1", "ani": 99.0, "af_query": 20.0, "af_ref": 20.0},
        {"ref": "/q/1", "query": "/q/1", "ani": 100.0, "af_query": 100.0, "af_ref": 100.0},
    ]
    best = li.best_hits(hits, refs, min_align_fraction=50.0)
    assert best["/q/1"]["species"] == "Clavibacter michiganensis" and best["/q/1"]["ani"] == 97.0


def _fake_runner(table, calls=None):
    def run(queries, references, threads):
        if calls is not None:
            calls.append([q.name for q in queries])
        return [
            {"ref": f"/panel/{ref}", "query": str(q), "ani": ani, "af_query": af, "af_ref": af}
            for q in queries for ref, ani, af in table.get(q.name, [])
        ]
    return run


TABLE = {
    "GCA_000000004.1_d.fna": [("GCF_000000001.1_a.fna", 98.7, 85.0),
                              ("GCF_000000003.1_c.fna", 78.0, 30.0)],
    "unnamed_e.fna": [("GCF_000000003.1_c.fna", 97.5, 90.0)],
    "GCA_000000006.1_f.fna": [("GCF_000000003.1_c.fna", 88.0, 60.0)],
}


@pytest.fixture
def no_stat(monkeypatch):
    monkeypatch.setattr(li, "_query_key", lambda path: path.name)


def test_local_check_resolves_excluded_and_unchecked(tmp_path, no_stat):
    panel = li.apply_local_check(_panel(), {}, tmp_path, runner=_fake_runner(TABLE))
    by_name = {g.path.name: g for g in panel.genomes}
    d, e, f = (by_name[n] for n in ("GCA_000000004.1_d.fna", "unnamed_e.fna", "GCA_000000006.1_f.fna"))
    assert d.scored_as == "target" and d.checked_locally and d.local_ani == 98.7
    assert d.reason.startswith("local ANI check: best match Clavibacter michiganensis")
    assert e.scored_as == "neighbor" and e.reclassified
    assert f.scored_as is None and not f.checked_locally and "inconclusive" in f.reason
    assert [g.path.name for g in panel.locally_resolved] == ["GCA_000000004.1_d.fna", "unnamed_e.fna"]
    assert panel.unchecked == [] and len(panel.excluded) == 1
    assert "2 resolved (1 target, 1 neighbor), 1 left as NCBI decided" in panel.notes[0]
    assert "2 resolved by local ANI" in panel.summary()
    assert panel.cache_key()["locally_resolved"] == [
        "GCA_000000004.1_d.fna:target", "unnamed_e.fna:neighbor",
    ]


def test_species_target_needs_species_threshold_for_target_call(tmp_path, no_stat):
    table = {"GCA_000000004.1_d.fna": [("GCF_000000001.1_a.fna", 95.5, 85.0)]}
    panel = li.apply_local_check(
        _panel("Clavibacter michiganensis"), {}, tmp_path, runner=_fake_runner(table),
    )
    d = next(g for g in panel.genomes if g.path.name == "GCA_000000004.1_d.fna")
    assert d.scored_as is None and "(< 96%)" in d.reason


def test_local_results_are_cached(tmp_path, no_stat):
    calls = []
    li.apply_local_check(_panel(), {}, tmp_path, runner=_fake_runner(TABLE, calls))
    li.apply_local_check(_panel(), {}, tmp_path, runner=_fake_runner(TABLE, calls))
    assert len(calls) == 1
    li.apply_local_check(_panel(), {"min_align_fraction": 70}, tmp_path, runner=_fake_runner(TABLE, calls))
    assert len(calls) == 2


def test_local_check_failures_keep_ncbi_results(tmp_path, no_stat, monkeypatch):
    def broken(*_):
        raise subprocess.CalledProcessError(1, "skani")

    panel = li.apply_local_check(_panel(), {}, tmp_path, runner=broken)
    assert len(panel.excluded) == 2 and "NCBI results kept" in panel.notes[0]
    monkeypatch.setattr(li.shutil, "which", lambda name: None)
    panel = li.apply_local_check(_panel(), {}, tmp_path)
    assert "skani not found" in panel.notes[0]


def test_nothing_to_check_leaves_panel_untouched(tmp_path):
    panel = PanelIdentity(_panel().genomes[:3], "Clavibacter", 96.0)
    assert li.apply_local_check(panel, {}, tmp_path, runner=_fake_runner({})) is panel
    assert "locally_resolved" not in panel.cache_key()


def test_reports_list_locally_resolved_genomes(tmp_path, no_stat):
    panel = li.apply_local_check(_panel(), {}, tmp_path, runner=_fake_runner(TABLE))
    data = panel.to_dict()
    legacy.write_identity_tsv(data, tmp_path)
    tsv = (tmp_path / "excluded_panel.tsv").read_text()
    assert "local_species" in tsv.splitlines()[0]
    files = [line.split("\t")[0] for line in tsv.splitlines()[1:]]
    assert "GCA_000000004.1_d.fna" in files and files.count("unnamed_e.fna") == 1
    page = legacy._identity_check_html(data)
    assert "Resolved by local ANI check (2)" in page and "98.7%" in page


def test_validate_config_checks_local_settings():
    cfg = json.loads((Path(__file__).resolve().parents[2] / "config" / "config.json").read_text())
    cfg["targets"] = cfg.get("targets") or ["targets"]
    cfg["neighbors"] = cfg.get("neighbors") or ["neighbors"]
    validate_config(cfg)
    cfg["identity_check"]["local_check"] = {"enabled": True, "min_ani": 120}
    with pytest.raises(ValueError, match="local_check.min_ani"):
        validate_config(cfg)


SKANI = shutil.which("skani") or str(Path.home() / "micromamba/envs/genomic-uniquity-tools/bin/skani")


def _panel_fasta(name: str) -> Path:
    """These genomes left the target panel when it was cut to the C. michiganensis keep list."""
    root = Path(__file__).resolve().parents[3]
    for folder in (
        root / "test_data/target_genome",
        root / "test_data/neighbor_genomes",
        root / "test_data/panel_records/parked/neighbor_over_cap",
    ):
        path = folder / name
        if path.is_file():
            return path
    return root / "test_data/target_genome" / name


LIVE = [
    _panel_fasta("GCA_032912845.1_ASM3291284v1_genomic.fna"),
    _panel_fasta("GCA_032912855.1_ASM3291285v1_genomic.fna"),
    _panel_fasta("GCA_003576105.1_ASM357610v1_genomic.fna"),
]


@pytest.mark.skipif(not Path(SKANI).exists() or not all(p.exists() for p in LIVE),
                    reason="skani or panel genomes not available")
def test_live_skani_resolves_a_genome_ncbi_could_not_check(tmp_path):
    ref, same_species, other_species = LIVE
    panel = PanelIdentity((
        GenomeIdentity(ref, "target", None, "OK", "Clavibacter michiganensis", 99.0, "target", "ok"),
        GenomeIdentity(other_species, "target", None, "OK", "Clavibacter insidiosus", 99.0,
                       "target", "ok"),
        GenomeIdentity(same_species, "target", None, None, None, None, "target",
                       "not checked: NCBI unavailable"),
    ), "Clavibacter michiganensis", 96.0)
    runner = lambda q, r, t: li.run_skani(q, r, t, skani=SKANI)  # noqa: E731
    checked = li.apply_local_check(panel, {}, tmp_path, threads=2, runner=runner)
    genome = checked.genomes[2]
    assert genome.checked_locally and genome.scored_as == "target"
    assert genome.local_species == "Clavibacter michiganensis" and genome.local_ani > 99
