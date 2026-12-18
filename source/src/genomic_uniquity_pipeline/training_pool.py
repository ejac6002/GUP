#training_pool.py - pull and contribute Guppy training rows through a GitHub repo.

from __future__ import annotations

import argparse
import base64
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

from .training_log import (
    TRAINING_FIELDS,
    merge_training_rows,
    read_rows,
)

DEFAULT_REPO = "ejac6002/GUP-training"
DEFAULT_BRANCH = "main"
DEFAULT_CACHE = "source/data/training_pool"
TOKEN_FILE = "source/config/training_pool.token"
COMBINED_NAME = "training_data.tsv"
SHARD_DIR = "runs"
_REPO_RE = re.compile(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$")
_SAFE_SHARD = re.compile(r"[^A-Za-z0-9._-]+")
_GIT_TIMEOUT = 120
SKIP_CONTRIBUTE_ENV = "GUP_SKIP_POOL_CONTRIBUTE"
PUBLIC_POOL_DISCLAIMER = (
    "The default Guppy pool is a public GitHub repository. Anyone can read, "
    "clone, and download its training rows. A contributed run publishes the "
    "target label, contig accessions, marker coordinates, and pass/fail results. "
    "Do not contribute a run whose organism, accessions, or assay results are private. "
    "Uncheck Contribute, or keep the run local, and use a private pool instead."
)


def pool_config(cfg: dict) -> dict:
    raw = cfg.get("training_pool")
    return raw if isinstance(raw, dict) else {}


def pool_enabled(cfg: dict) -> bool:
    return bool(pool_config(cfg).get("enabled", True))


def contribute_enabled(cfg: dict) -> bool:
    pool = pool_config(cfg)
    if not pool.get("enabled", True):
        return False
    return bool(pool.get("contribute", True))


def cli_contribute_choice(
    cfg: dict,
    *,
    append: bool | None = None,
    interactive: bool | None = None,
    ui: bool | None = None,
    ask=input,
) -> bool | None:
    """Decide whether a command-line run should upload. None leaves the current choice."""
    if ui is None:
        ui = os.environ.get("GUP_UI_EVENTS", "").strip().lower() in {"1", "true", "yes"}
    if ui:
        return None
    if append is not None:
        return bool(append)
    if not contribute_enabled(cfg):
        return None
    if interactive is None:
        interactive = sys_stdin_stdout_tty()
    repo = str(pool_config(cfg).get("repo") or DEFAULT_REPO)
    if not interactive:
        print(
            "training pool: keeping this run local because the command line "
            "is not interactive. Pass --append-pool to upload, or --no-append-pool "
            "to keep it local.",
            flush=True,
        )
        return False
    print(PUBLIC_POOL_DISCLAIMER, flush=True)
    while True:
        try:
            answer = str(ask(f"Append this run's results to {repo}? [y/N] ")).strip().lower()
        except EOFError:
            answer = ""
        if answer in ("y", "yes"):
            return True
        if answer in ("", "n", "no"):
            return False
        print("Please answer y or n.", flush=True)


def sys_stdin_stdout_tty() -> bool:
    return bool(getattr(sys.stdin, "isatty", lambda: False)() and getattr(sys.stdout, "isatty", lambda: False)())


def apply_cli_contribute_choice(choice: bool | None) -> str:
    if choice is True:
        os.environ.pop(SKIP_CONTRIBUTE_ENV, None)
        return "training pool: this run will append its results after it finishes"
    if choice is False:
        os.environ[SKIP_CONTRIBUTE_ENV] = "1"
        return "training pool: this run will stay local and will not be uploaded"
    return ""


def _project_path(value: str | Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    from .app.config_form import repo_root
    return repo_root() / path


def training_path(cfg: dict) -> Path:
    training = cfg.get("training_log") if isinstance(cfg.get("training_log"), dict) else {}
    return _project_path(str(training.get("path") or "source/data/training_data.tsv"))


def cache_dir(cfg: dict) -> Path:
    pool = pool_config(cfg)
    return _project_path(str(pool.get("cache_dir") or DEFAULT_CACHE))


def token_path() -> Path:
    return _project_path(TOKEN_FILE)


def repo_url(repo: str) -> str:
    """Git URL for ``owner/name``, or the value itself when it is already a remote."""
    text = repo.strip()
    if not text:
        raise ValueError(
            "Set the shared training pool repository.\n\n"
            "How to fix it: Use owner/name, such as ejac6002/GUP-training, "
            "or a git URL for that repository."
        )
    if "://" in text or text.startswith("git@") or text.startswith("/") or text.startswith("."):
        return text
    if _REPO_RE.fullmatch(text):
        return f"https://github.com/{text}.git"
    raise ValueError(
        f"The shared training pool repository is not valid: {text}\n\n"
        "How to fix it: Use owner/name, such as ejac6002/GUP-training."
    )


def read_token() -> str:
    """Token for a private pool, or for contributing. Empty when this machine has none."""
    for key in ("GUP_TRAINING_TOKEN", "GITHUB_TOKEN"):
        value = os.environ.get(key, "").strip()
        if value:
            return value
    path = token_path()
    if path.is_file():
        value = path.read_text(encoding="utf-8").strip()
        if value:
            return value
    gh = shutil.which("gh")
    if gh:
        try:
            result = subprocess.run(
                [gh, "auth", "token"],
                check=False,
                capture_output=True,
                text=True,
                timeout=15,
            )
        except (OSError, subprocess.TimeoutExpired):
            return ""
        if result.returncode == 0:
            return result.stdout.strip()
    return ""


def save_token(token: str) -> Path:
    """Write the pool token to a local file that git ignores."""
    path = token_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(token.strip() + "\n", encoding="utf-8")
    try:
        path.chmod(0o600)
    except OSError:
        pass
    return path


def clear_token() -> None:
    path = token_path()
    if path.is_file():
        path.unlink()


def token_saved() -> bool:
    return bool(read_token())


def shard_filename(run_id: str) -> str:
    cleaned = _SAFE_SHARD.sub("_", run_id.strip()).strip("._") or "run"
    return f"{cleaned}.tsv"


def _redact(text: str, token: str) -> str:
    cleaned = text or ""
    if token:
        cleaned = cleaned.replace(token, "***")
    return cleaned


def _needs_auth(url: str) -> bool:
    return url.startswith("https://") or url.startswith("http://")


def _git_env(token: str, url: str) -> dict[str, str]:
    env = os.environ.copy()
    env["GIT_TERMINAL_PROMPT"] = "0"
    env["GCM_INTERACTIVE"] = "never"
    if token and _needs_auth(url):
        # GitHub rejects a second Authorization header, and gh's credential
        # helper already adds one. Basic auth with the token is what GitHub accepts.
        basic = base64.b64encode(f"x-access-token:{token}".encode()).decode()
        env["GIT_CONFIG_COUNT"] = "2"
        env["GIT_CONFIG_KEY_0"] = "credential.helper"
        env["GIT_CONFIG_VALUE_0"] = ""
        env["GIT_CONFIG_KEY_1"] = "http.extraHeader"
        env["GIT_CONFIG_VALUE_1"] = f"AUTHORIZATION: basic {basic}"
    return env


def _git(
    args: Sequence[str],
    *,
    cwd: Path | None = None,
    token: str = "",
    url: str = "",
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    git = shutil.which("git")
    if not git:
        raise RuntimeError(
            "Git is not installed, so Guppy cannot reach the shared training pool.\n\n"
            "How to fix it: Install Git, then pull the pool again."
        )
    try:
        result = subprocess.run(
            [git, *args],
            cwd=None if cwd is None else str(cwd),
            env=_git_env(token, url),
            capture_output=True,
            text=True,
            timeout=_GIT_TIMEOUT,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            "The shared training pool did not respond in time.\n\n"
            "How to fix it: Check the network, then pull the pool again."
        ) from exc
    except OSError as exc:
        raise RuntimeError(f"Could not run git ({exc}).") from exc
    if check and result.returncode != 0:
        detail = _redact((result.stderr or result.stdout or "").strip(), token)
        raise RuntimeError(detail or f"git {' '.join(args)} failed")
    return result


def _branch(cfg: dict) -> str:
    return str(pool_config(cfg).get("branch") or DEFAULT_BRANCH).strip() or DEFAULT_BRANCH


def _remote(cfg: dict) -> str:
    return repo_url(str(pool_config(cfg).get("repo") or DEFAULT_REPO))


def _ensure_identity(cache: Path) -> None:
    _git(["config", "user.name", "GUP training pool"], cwd=cache)
    _git(["config", "user.email", "gup-training@localhost"], cwd=cache)


def _sync_cache(cfg: dict, token: str) -> Path:
    """Clone or update the pool checkout. Returns the cache folder."""
    url = _remote(cfg)
    branch = _branch(cfg)
    cache = cache_dir(cfg)
    git_dir = cache / ".git"
    if cache.exists() and not git_dir.is_dir():
        raise RuntimeError(
            f"{cache} is in the way of the training-pool checkout.\n\n"
            "How to fix it: Move or remove that folder, then pull the pool again."
        )
    if not git_dir.is_dir():
        cache.parent.mkdir(parents=True, exist_ok=True)
        if cache.exists():
            shutil.rmtree(cache)
        _git(["clone", "--branch", branch, url, str(cache)], token=token, url=url, check=False)
        if not (cache / ".git").is_dir():
            # An empty GitHub repo has no branch yet.
            if cache.exists():
                shutil.rmtree(cache)
            _git(["clone", url, str(cache)], token=token, url=url)
            _git(["checkout", "-B", branch], cwd=cache, token=token, url=url)
        _ensure_identity(cache)
        return cache
    _git(["remote", "set-url", "origin", url], cwd=cache)
    fetch = _git(["fetch", "origin", branch], cwd=cache, token=token, url=url, check=False)
    if fetch.returncode != 0:
        # Empty remotes have nothing to fetch.
        heads = _git(["ls-remote", "--heads", "origin", branch], cwd=cache, token=token, url=url)
        if heads.stdout.strip():
            detail = _redact((fetch.stderr or fetch.stdout or "").strip(), token)
            raise RuntimeError(detail or "could not fetch the shared training pool")
        _git(["checkout", "-B", branch], cwd=cache, token=token, url=url)
        _ensure_identity(cache)
        return cache
    _git(["checkout", "-B", branch, f"origin/{branch}"], cwd=cache, token=token, url=url)
    _ensure_identity(cache)
    return cache


def pool_rows(cache: Path) -> list[dict]:
    """Every training row stored in the pool checkout."""
    rows: list[dict] = []
    combined = cache / COMBINED_NAME
    if combined.is_file():
        rows.extend(read_rows(combined))
    shard_root = cache / SHARD_DIR
    if shard_root.is_dir():
        for path in sorted(shard_root.glob("*.tsv")):
            rows.extend(read_rows(path))
    return rows


def write_shard(path: Path, rows: Sequence[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRAINING_FIELDS, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in TRAINING_FIELDS})


def rebuild_combined(cache: Path) -> int:
    """Rewrite training_data.tsv from the run shards. Combined-only rows stay."""
    by_run: dict[str, list[dict]] = {}
    combined = cache / COMBINED_NAME
    if combined.is_file():
        for row in read_rows(combined):
            run_id = str(row.get("run_id") or "").strip()
            if run_id:
                by_run.setdefault(run_id, []).append(row)
    shard_root = cache / SHARD_DIR
    if shard_root.is_dir():
        for path in sorted(shard_root.glob("*.tsv")):
            shard_rows = read_rows(path)
            if not shard_rows:
                continue
            run_id = str(shard_rows[0].get("run_id") or path.stem).strip()
            by_run[run_id] = shard_rows
    ordered: list[dict] = []
    for run_id in sorted(by_run):
        ordered.extend(by_run[run_id])
    write_shard(combined, ordered)
    return len(ordered)


def _require_pool(cfg: dict, *, write: bool = False) -> tuple[str, str]:
    if not pool_enabled(cfg):
        return "", ""
    url = _remote(cfg)
    token = read_token()
    if write and _needs_auth(url) and not token:
        raise RuntimeError(
            "Contributing to the shared training pool needs a GitHub token.\n\n"
            "How to fix it: In the app, open Guppy, Shared pool, and paste a GitHub "
            "token that can write to that repository. The public pool can still be "
            "pulled without a token."
        )
    return url, token


def _friendly_git_error(detail: str) -> str:
    text = detail.lower()
    if "authentication" in text or "403" in text or "401" in text or "permission" in text:
        return (
            "GitHub refused access to the shared training pool.\n\n"
            "How to fix it: If this is a private pool, confirm this GitHub account "
            "is a collaborator and save a token that can read it. A public pool "
            "does not need a token to pull."
        )
    if "not found" in text or "404" in text or "does not exist" in text:
        return (
            "The shared training pool repository was not found.\n\n"
            "How to fix it: Check the repository name. If the pool is private, "
            "save a collaborator token that can see it."
        )
    return (
        f"Could not reach the shared training pool ({detail}).\n\n"
        "How to fix it: Check the repository name, the token, and the network, "
        "then try again."
    )


def pull_training_pool(cfg: dict, local_path: Path | None = None) -> str:
    """Merge the shared pool into the local training log. Empty when the pool is off."""
    if not pool_enabled(cfg):
        return ""
    try:
        _url, token = _require_pool(cfg)
        cache = _sync_cache(cfg, token)
        dest = Path(local_path) if local_path is not None else training_path(cfg)
        added = merge_training_rows(dest, pool_rows(cache))
    except (RuntimeError, ValueError, OSError) as exc:
        message = str(exc)
        if "How to fix it:" not in message:
            message = _friendly_git_error(message)
        return f"training pool: {message}"
    if added:
        return f"training pool: merged {added} row(s) into {dest}"
    return "training pool: local log already has the shared rows"


def _commit_and_push(cache: Path, token: str, url: str, branch: str, message: str) -> None:
    _git(["add", COMBINED_NAME, SHARD_DIR], cwd=cache)
    status = _git(["status", "--porcelain"], cwd=cache)
    if not status.stdout.strip():
        return
    _git(["commit", "-m", message], cwd=cache)
    for _attempt in range(3):
        pushed = _git(["push", "-u", "origin", f"HEAD:{branch}"], cwd=cache, token=token, url=url, check=False)
        if pushed.returncode == 0:
            return
        _git(["fetch", "origin", branch], cwd=cache, token=token, url=url, check=False)
        rebase = _git(
            ["pull", "--rebase", "origin", branch],
            cwd=cache, token=token, url=url, check=False,
        )
        if rebase.returncode != 0:
            _git(["rebase", "--abort"], cwd=cache, check=False)
            detail = _redact((pushed.stderr or rebase.stderr or "").strip(), token)
            raise RuntimeError(detail or "could not push the shared training pool")
    raise RuntimeError("could not push the shared training pool after several tries")


def contribute_training_pool(
    cfg: dict,
    *,
    run_id: str | None = None,
    local_path: Path | None = None,
) -> str:
    """Upload local run shards the pool does not have yet."""
    if os.environ.get(SKIP_CONTRIBUTE_ENV) == "1":
        return "training pool: this run was kept local and was not uploaded"
    if not contribute_enabled(cfg):
        return ""
    try:
        url, token = _require_pool(cfg, write=True)
        cache = _sync_cache(cfg, token)
        dest = Path(local_path) if local_path is not None else training_path(cfg)
        local_rows = read_rows(dest)
        if run_id:
            local_rows = [row for row in local_rows if row.get("run_id") == run_id]
        remote_ids = logged_run_ids_from_rows(pool_rows(cache))
        grouped: dict[str, list[dict]] = {}
        for row in local_rows:
            rid = str(row.get("run_id") or "").strip()
            if not rid or rid in remote_ids:
                continue
            grouped.setdefault(rid, []).append(row)
        if not grouped:
            return "training pool: no new local runs to contribute"
        shard_root = cache / SHARD_DIR
        shard_root.mkdir(parents=True, exist_ok=True)
        for rid, rows in grouped.items():
            write_shard(shard_root / shard_filename(rid), rows)
        rebuild_combined(cache)
        label = run_id or f"{len(grouped)} run(s)"
        _commit_and_push(
            cache, token, url, _branch(cfg),
            f"Add Guppy training rows from {label}",
        )
    except (RuntimeError, ValueError, OSError) as exc:
        message = str(exc)
        if "How to fix it:" not in message:
            message = _friendly_git_error(message)
        return f"training pool: {message}"
    rows_written = sum(len(rows) for rows in grouped.values())
    return (
        f"training pool: contributed {rows_written} row(s) "
        f"from {len(grouped)} run(s)"
    )


def logged_run_ids_from_rows(rows: Sequence[dict]) -> set[str]:
    return {str(row.get("run_id") or "") for row in rows if str(row.get("run_id") or "")}


def sync_training_pool(cfg: dict, *, run_id: str | None = None) -> list[str]:
    """Pull the pool, and contribute when a finished run_id is given."""
    messages: list[str] = []
    pulled = pull_training_pool(cfg)
    if pulled:
        messages.append(pulled)
    if run_id:
        contributed = contribute_training_pool(cfg, run_id=run_id)
        if contributed:
            messages.append(contributed)
    return messages


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Guppy shared training pool")
    sub = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("pull", "Merge the shared pool into the local training log"),
        ("contribute", "Upload local runs the pool does not have yet"),
    ):
        item = sub.add_parser(name, help=help_text)
        item.add_argument("--config", type=Path, required=True)
        item.add_argument("--training", type=Path, help="Local training TSV; default is training_log.path")
        if name == "contribute":
            item.add_argument("--run-id", help="Contribute only this run_id")
    token_cmd = sub.add_parser("save-token", help="Save a GitHub token for a private pool or for contributing")
    token_cmd.add_argument("token")
    args = parser.parse_args(argv)

    if args.command == "save-token":
        path = save_token(args.token)
        print(f"saved training pool token to {path}")
        return

    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    local = args.training
    if args.command == "pull":
        print(pull_training_pool(cfg, local) or "training pool is off")
        return
    print(PUBLIC_POOL_DISCLAIMER)
    print(contribute_training_pool(cfg, run_id=args.run_id, local_path=local) or "training pool contribute is off")


if __name__ == "__main__":
    main()
