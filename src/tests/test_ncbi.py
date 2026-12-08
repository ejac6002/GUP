# test_ncbi.py - NCBI FASTA download + local cache (ncbi.py)
# Covers Datasets assembly packages and nuccore efetch fallback (NC_*).
# Not a BLAST database test.
import io
import json
import zipfile
from pathlib import Path
from urllib.error import HTTPError

from genomic_uniquity_pipeline.ncbi import download_accessions, run_download_name
from genomic_uniquity_pipeline.pipeline import ncbi_download_dir, remember_downloaded_panels


def test_ncbi_accessions_are_downloaded_and_cached(monkeypatch, tmp_path):
    archive_buffer = io.BytesIO()

    with zipfile.ZipFile(archive_buffer, "w") as archive:
        archive.writestr("ncbi_dataset/data/GCF_001/genomic.fna", ">contig_1\nACGT\n")

    class Response:
        
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def read(self):
            return archive_buffer.getvalue()

    calls = []
    monkeypatch.setattr("urllib.request.urlopen", lambda url, timeout: calls.append(url) or Response())
    cache = tmp_path / "cache"

    first = download_accessions(["GCF_000001.1"], cache, "targets")
    second = download_accessions(["GCF_000001.1"], cache, "targets")

    assert first == second
    assert Path(first[0]).name == "GCF_001.fna"
    assert len(calls) == 1
    assert (cache / "targets" / "ncbi_manifest.json").exists()
    manifest = json.loads((cache / "targets" / "ncbi_manifest.json").read_text())
    assert manifest["accessions"] == ["GCF_000001.1"]
    assert "Datasets" in manifest["source"]


def test_ncbi_falls_back_to_efetch_for_nucleotide_ids(monkeypatch, tmp_path):
    empty_zip = io.BytesIO()
    with zipfile.ZipFile(empty_zip, "w") as archive:
        archive.writestr("README.md", "no genomes\n")

    class DatasetsResponse:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def read(self):
            return empty_zip.getvalue()

    class EfetchResponse:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def read(self):
            return b">NC_135653.1 example\nATGC\n"

    def fake_urlopen(url, timeout):
        if "datasets" in url:
            return DatasetsResponse()
        if "efetch" in url:
            return EfetchResponse()
        raise HTTPError(url, 404, "missing", hdrs=None, fp=None)

    monkeypatch.setattr("urllib.request.urlopen", fake_urlopen)
    cache = tmp_path / "cache"
    paths = download_accessions(["NC_135653.1"], cache, "blast_database")
    assert len(paths) == 1
    assert Path(paths[0]).name == "NC_135653.1.fna"
    text = Path(paths[0]).read_text()
    assert text.startswith(">NC_135653.1")
    manifest = json.loads((cache / "blast_database" / "ncbi_manifest.json").read_text())
    assert "efetch" in manifest["source"]


def test_download_folder_uses_the_run_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    named = ncbi_download_dir({"archive_label": "bydv23", "output_prefix": "output/other"})
    assert named == (tmp_path / "test_data" / "ncbi" / "bydv23").resolve()
    from_output = ncbi_download_dir({"output_prefix": "output/bydv23"})
    assert from_output == named
    assert run_download_name("BYDV 23", "") == "BYDV_23"


def test_a_downloaded_panel_is_replaced_by_its_folder(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    folder = tmp_path / "test_data" / "ncbi" / "bydv23" / "targets"
    folder.mkdir(parents=True)
    (folder / "NC_1.fna").write_text(">NC_1\nAC\n", encoding="utf-8")
    config = tmp_path / "config.json"
    cfg = {
        "archive_label": "bydv23",
        "output_prefix": "output/bydv23",
        "targets": {"accessions": ["NC_1"]},
        "neighbors": ["neighbors"],
    }
    config.write_text(json.dumps(cfg), encoding="utf-8")

    adopted = remember_downloaded_panels(cfg, config, ncbi_download_dir(cfg))

    assert adopted == {"targets": "test_data/ncbi/bydv23/targets"}
    assert cfg["targets"] == ["test_data/ncbi/bydv23/targets"]
    assert cfg["neighbors"] == ["neighbors"]
    saved = json.loads(config.read_text(encoding="utf-8"))
    assert saved["targets"] == ["test_data/ncbi/bydv23/targets"]
    assert saved["neighbors"] == ["neighbors"]
    assert saved["archive_label"] == "bydv23"
