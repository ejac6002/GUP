"""Private training-pool pull and contribute against a local git remote."""
import csv
import json
import subprocess
from pathlib import Path

from genomic_uniquity_pipeline import training_log, training_pool
from genomic_uniquity_pipeline.pipeline import validate_config


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True)


def _row(**overrides):
    row = {
        "candidate_id": "P00001", "template_id": "region_1|ctg_(11..30)", "contig": "ctg",
        "start_pos": 11, "end_pos": 30, "sequence": "GGCCAATTGGCCAATTGGCC",
        "mappability_mean": 0.8, "mup_conservation_pct": 95.0,
        "left": "ACGT", "right": "TGCA", "internal": "GGGG",
        "left_tm": 60.1, "right_tm": 61.2, "internal_tm": 70.0, "left_gc": 55.0, "right_gc": 60.0,
        "penalty": 0.5, "amplicon_length": 150, "template_gc_content": 0.625,
        "test_errors": 0, "strict_sensitivity": 0.9, "tolerant_sensitivity": 1.0,
        "off_target_count": 0, "blast_off_target_hits": 0, "pass": True,
    }
    row.update(overrides)
    return row


def _read(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _seed_remote(tmp_path: Path) -> Path:
    remote = tmp_path / "pool.git"
    seed = tmp_path / "seed"
    remote.mkdir()
    seed.mkdir()
    _git(remote, "init", "--bare")
    _git(seed, "init")
    _git(seed, "checkout", "-b", "main")
    training_log.append_training_rows(
        seed / "training_data.tsv", [_row()],
        run_id="shared_run", fingerprint="fp", target_label="clav",
    )
    _git(seed, "add", "training_data.tsv")
    _git(seed, "-c", "user.name=seed", "-c", "user.email=seed@example.test", "commit", "-m", "seed")
    _git(seed, "remote", "add", "origin", str(remote))
    _git(seed, "push", "-u", "origin", "main")
    return remote


def _cfg(tmp_path: Path, remote: Path) -> dict:
    return {
        "targets": ["targets"],
        "neighbors": ["neighbors"],
        "training_log": {"enabled": True, "path": str(tmp_path / "local.tsv")},
        "training_pool": {
            "enabled": True,
            "repo": str(remote),
            "branch": "main",
            "contribute": True,
            "cache_dir": str(tmp_path / "cache"),
        },
    }


def test_repo_url_accepts_owner_name_and_local_path(tmp_path):
    assert training_pool.repo_url("ejac6002/GUP-training") == (
        "https://github.com/ejac6002/GUP-training.git"
    )
    assert training_pool.repo_url(str(tmp_path)) == str(tmp_path)


def test_pull_merges_shared_rows_into_the_local_log(tmp_path):
    remote = _seed_remote(tmp_path)
    local = tmp_path / "local.tsv"
    training_log.append_training_rows(
        local, [_row(
            candidate_id="P00002", template_id="region_2|ctg_(41..60)",
            start_pos=41, end_pos=60,
        )],
        run_id="local_run", fingerprint="fp2", target_label="local",
    )
    message = training_pool.pull_training_pool(_cfg(tmp_path, remote), local)
    assert "merged 1 row" in message
    rows = _read(local)
    assert {row["run_id"] for row in rows} == {"local_run", "shared_run"}
    again = training_pool.pull_training_pool(_cfg(tmp_path, remote), local)
    assert "already has the shared rows" in again


def test_contribute_uploads_a_new_local_run(tmp_path):
    remote = _seed_remote(tmp_path)
    local = tmp_path / "local.tsv"
    training_log.append_training_rows(
        local, [_row(
            candidate_id="P00003", template_id="region_3|ctg_(71..90)",
            start_pos=71, end_pos=90,
        )],
        run_id="lab_run", fingerprint="fp3", target_label="lab",
    )
    cfg = _cfg(tmp_path, remote)
    message = training_pool.contribute_training_pool(cfg, local_path=local)
    assert "contributed 1 row" in message
    clone = tmp_path / "reader"
    _git(tmp_path, "clone", str(remote), str(clone))
    pooled = _read(clone / "training_data.tsv")
    assert {row["run_id"] for row in pooled} == {"shared_run", "lab_run"}
    assert (clone / "runs" / "lab_run.tsv").is_file()


def test_https_contribute_without_a_token_explains_the_fix(monkeypatch, tmp_path):
    monkeypatch.setattr(training_pool, "read_token", lambda: "")
    cfg = _cfg(tmp_path, tmp_path / "unused.git")
    cfg["training_pool"]["repo"] = "ejac6002/GUP-training"
    message = training_pool.contribute_training_pool(cfg, local_path=tmp_path / "local.tsv")
    assert "needs a GitHub token" in message
    assert "How to fix it:" in message


def test_public_https_pull_does_not_require_a_token(monkeypatch, tmp_path):
    monkeypatch.setattr(training_pool, "read_token", lambda: "")
    seen = {}

    def fake_sync(cfg, token):
        seen["token"] = token
        cache = tmp_path / "cache"
        cache.mkdir()
        training_log.append_training_rows(
            cache / "training_data.tsv", [_row()],
            run_id="shared_run", fingerprint="fp", target_label="clav",
        )
        return cache

    monkeypatch.setattr(training_pool, "_sync_cache", fake_sync)
    cfg = _cfg(tmp_path, tmp_path / "unused.git")
    cfg["training_pool"]["repo"] = "ejac6002/GUP-training"
    local = tmp_path / "local.tsv"
    message = training_pool.pull_training_pool(cfg, local)
    assert seen["token"] == ""
    assert "merged 1 row" in message


def test_cli_prompt_asks_before_append(monkeypatch):
    cfg = {"training_pool": {"enabled": True, "repo": "ejac6002/GUP-training", "contribute": True}}
    answers = iter(["maybe", "y"])
    assert training_pool.cli_contribute_choice(
        cfg, interactive=True, ui=False, ask=lambda _prompt: next(answers),
    ) is True
    assert training_pool.cli_contribute_choice(
        cfg, interactive=True, ui=False, ask=lambda _prompt: "n",
    ) is False
    assert training_pool.cli_contribute_choice(cfg, interactive=False, ui=False) is False
    assert training_pool.cli_contribute_choice(cfg, append=True, ui=False) is True
    assert training_pool.cli_contribute_choice(cfg, ui=True) is None


def test_skip_env_keeps_a_run_local(monkeypatch, tmp_path):
    monkeypatch.setenv(training_pool.SKIP_CONTRIBUTE_ENV, "1")
    message = training_pool.contribute_training_pool(
        _cfg(tmp_path, tmp_path / "unused.git"),
        local_path=tmp_path / "local.tsv",
    )
    assert "kept local" in message


def test_validate_config_requires_repo_when_pool_is_on():
    cfg = json.loads((Path(__file__).resolve().parents[2] / "config" / "config.json").read_text())
    cfg["targets"] = cfg.get("targets") or ["targets"]
    cfg["neighbors"] = cfg.get("neighbors") or ["neighbors"]
    cfg["training_pool"] = {"enabled": True, "repo": ""}
    try:
        validate_config(cfg)
    except ValueError as exc:
        assert "training_pool.repo" in str(exc)
    else:
        raise AssertionError("expected ValueError")
