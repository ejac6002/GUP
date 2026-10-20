# test_ncbi.py - NCBI FASTA download + local cache (ncbi.py)
# Covers Datasets assembly packages and nuccore efetch fallback (NC_*).
# Not a BLAST database test.
import io
import json
import zipfile
from pathlib import Path
from urllib.error import HTTPError

from genomic_uniquity_pipeline.ncbi import download_accessions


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
    text = Path(paths[0]).read_text()
    assert text.startswith(">NC_135653.1")
    manifest = json.loads((cache / "blast_database" / "ncbi_manifest.json").read_text())
    assert "efetch" in manifest["source"]
