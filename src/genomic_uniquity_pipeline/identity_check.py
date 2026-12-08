# identity_check.py - NCBI ANI taxonomy check deciding how each panel genome is scored
#
# NCBI Datasets runs an ANI (average nucleotide identity) taxonomy check on
# every assembly. Before SeqKit scoring, each target/neighbor genome's result
# decides whether its hit/miss counts as a target, a neighbor, or not at all:
#   - status Failed / Inconclusive            -> excluded (species target);
#       a genus target scores it by genus, since only the species call is in doubt
#       (excluded only if the best match and submitted species disagree on genus)
#   - status OK, match_status below_threshold_* -> scored by the submitted species
#       (best match is only the nearest other species, e.g. for type strains)
#   - status OK, best match is another species -> scored as neighbor
#   - status OK, best match == target species:
#       ANI >= min_ani                        -> scored as target
#       ANI <  min_ani                        -> excluded (borderline species call)
#   - no accession in filename / no report   -> folder label kept ("not checked")
# With identity_check.local_check enabled, excluded and not-checked genomes get a second,
# local check (skani ANI against NCBI-confirmed panel genomes; see local_identity.py).
# A one-word target (a genus, e.g. "Clavibacter") matches every species in it;
# min_ani is a species-level threshold, so it is not applied to a genus target.
# M.U.P. discovery still uses the panel folders unchanged.
from __future__ import annotations

import datetime as dt
import json
import logging
import os
import re
import socket
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Sequence

_DATASETS_REPORT = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
_ACCESSION = re.compile(r"^(GC[AF]_\d+\.\d+)")
_BATCH = 100
# Waits (seconds) before each retry of a batch that hit a temporary NCBI or network error.
RETRY_DELAYS = (2.0, 4.0, 8.0)


def accession_from_path(path: Path) -> str | None:
    match = _ACCESSION.match(Path(path).name)
    return match.group(1) if match else None


def species_binomial(name: str | None) -> str | None:
    words = (name or "").split()
    return " ".join(words[:2]) if len(words) >= 2 else None


def target_taxon(name: str | None) -> str | None:
    """Genus ("Clavibacter") or binomial ("Clavibacter michiganensis") to score as target."""
    words = (name or "").split()
    return " ".join(words[:2]) if words else None


def in_target_taxon(species: str | None, target: str) -> bool:
    rank = len(target.split())
    words = (species or "").split()
    return len(words) >= rank and " ".join(words[:rank]) == target


def _identity_from_report(report: dict) -> dict:
    ani = report.get("average_nucleotide_identity") or {}
    best = ani.get("best_ani_match") or {}
    return {
        "found": True,
        "taxonomy_check_status": ani.get("taxonomy_check_status"),
        "best_match_species": species_binomial(best.get("organism_name")),
        "best_match_ani": best.get("ani"),
        "match_status": ani.get("match_status"),
        "submitted_species": ani.get("submitted_species"),
        "fetched": dt.date.today().isoformat(),
    }


def _request_reports(accessions: Sequence[str]) -> list[dict]:
    """Fetch Datasets genome reports for one batch, following pagination."""
    reports: list[dict] = []
    token = ""
    headers = {"Accept": "application/json"}
    if os.environ.get("NCBI_API_KEY"):
        headers["api-key"] = os.environ["NCBI_API_KEY"]
    while True:
        query = {"page_size": 1000}
        if token:
            query["page_token"] = token
        url = (
            _DATASETS_REPORT
            + urllib.parse.quote(",".join(accessions), safe=",.")
            + "/dataset_report?"
            + urllib.parse.urlencode(query)
        )
        request = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(request, timeout=120) as response:
            payload = json.loads(response.read().decode("utf-8"))
        reports.extend(payload.get("reports") or [])
        token = payload.get("next_page_token") or ""
        if not token:
            return reports


def is_transient(exc: BaseException) -> bool:
    """Rate limits, server errors, timeouts and dropped connections are worth retrying."""
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code == 429 or exc.code >= 500
    return isinstance(exc, (urllib.error.URLError, TimeoutError, socket.timeout, ConnectionError))


def request_reports_with_retry(
    accessions: Sequence[str],
    *,
    delays: Sequence[float] = RETRY_DELAYS,
    sleep: Callable[[float], None] = time.sleep,
    request: Callable[[Sequence[str]], list[dict]] | None = None,
) -> list[dict]:
    """``_request_reports`` retried after each delay on temporary errors; others raise at once."""
    request = request or _request_reports
    for attempt, delay in enumerate([*delays, None], 1):
        try:
            return request(accessions)
        except Exception as exc:
            if delay is None or not is_transient(exc):
                raise
            logging.warning(
                "identity check: NCBI request for %d accession(s) failed (%s); "
                "retry %d/%d in %gs", len(accessions), exc, attempt, len(delays), delay,
            )
            sleep(delay)
    raise AssertionError("unreachable")


def fetch_identity_reports(accessions: Sequence[str], cache_path: Path) -> dict[str, dict]:
    """Return ``accession -> identity`` using ``cache_path``, fetching only uncached accessions.

    Accessions NCBI has no report for are cached with ``found: False`` so they
    are not re-requested. A network failure is logged and leaves those
    accessions out of the result (treated as "not checked").
    """
    cache: dict[str, dict] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            logging.warning("identity check: unreadable cache %s; refetching", cache_path)
            cache = {}
    wanted = list(dict.fromkeys(a for a in accessions if a))
    # Entries cached before match_status was stored are refetched.
    missing = [
        accession for accession in wanted
        if accession not in cache
        or (cache[accession].get("found") and "match_status" not in cache[accession])
    ]
    fetched_any = False
    for start in range(0, len(missing), _BATCH):
        batch = missing[start:start + _BATCH]
        try:
            reports = request_reports_with_retry(batch)
        except Exception as exc:
            logging.warning(
                "identity check: NCBI request failed for %d accession(s): %s", len(batch), exc,
            )
            continue
        by_accession: dict[str, dict] = {}
        for report in reports:
            identity = _identity_from_report(report)
            for key in (report.get("accession"), report.get("paired_accession"),
                        report.get("current_accession")):
                if key:
                    by_accession[key] = identity
        for accession in batch:
            cache[accession] = by_accession.get(accession, {
                "found": False, "fetched": dt.date.today().isoformat(),
            })
        fetched_any = True
    if fetched_any:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, indent=2, sort_keys=True), encoding="utf-8")
    return {accession: cache[accession] for accession in wanted if accession in cache}


@dataclass(frozen=True)
class GenomeIdentity:
    path: Path
    folder: str             # "target" or "neighbor": the panel it was configured in
    accession: str | None
    status: str | None      # NCBI taxonomy_check_status
    species: str | None     # NCBI best ANI match, binomial
    ani: float | None
    scored_as: str | None   # "target", "neighbor", or None when excluded
    reason: str
    checked_locally: bool = False       # the local ANI check decided scored_as
    local_species: str | None = None    # species of the best local ANI reference
    local_ani: float | None = None
    local_af: float | None = None       # % of this genome aligned to that reference
    local_reference: str | None = None  # reference genome file name

    @property
    def reclassified(self) -> bool:
        return self.scored_as is not None and self.scored_as != self.folder

    def to_dict(self) -> dict:
        data = asdict(self)
        data["path"] = str(self.path)
        data["file"] = self.path.name
        data["reclassified"] = self.reclassified
        return data


@dataclass(frozen=True)
class PanelIdentity:
    genomes: tuple[GenomeIdentity, ...]
    target_species: str
    min_ani: float
    notes: tuple[str, ...] = ()

    @property
    def targets(self) -> list[Path]:
        return [g.path for g in self.genomes if g.scored_as == "target"]

    @property
    def neighbors(self) -> list[Path]:
        return [g.path for g in self.genomes if g.scored_as == "neighbor"]

    @property
    def reclassified(self) -> list[GenomeIdentity]:
        return [g for g in self.genomes if g.reclassified]

    @property
    def excluded(self) -> list[GenomeIdentity]:
        return [g for g in self.genomes if g.scored_as is None]

    @property
    def unchecked(self) -> list[GenomeIdentity]:
        return [
            g for g in self.genomes
            if g.status is None and g.scored_as is not None and not g.checked_locally
        ]

    @property
    def locally_resolved(self) -> list[GenomeIdentity]:
        return [g for g in self.genomes if g.checked_locally]

    def summary(self) -> str:
        threshold = f", ANI ≥ {self.min_ani:g}" if len(self.target_species.split()) >= 2 else ""
        local = f", {len(self.locally_resolved)} resolved by local ANI" if self.locally_resolved else ""
        return (
            f"identity check ({self.target_species}{threshold}): "
            f"scoring {len(self.targets)} target(s) + {len(self.neighbors)} neighbor(s); "
            f"{len(self.reclassified)} reclassified, {len(self.excluded)} excluded, "
            f"{len(self.unchecked)} not checked{local}"
        )

    def cache_key(self) -> dict:
        """Outcome fingerprint: changes whenever a genome would be scored differently."""
        key = {
            "target_species": self.target_species,
            "min_ani": self.min_ani,
            "reclassified": sorted(f"{g.path.name}:{g.scored_as}" for g in self.reclassified),
            "excluded": sorted(g.path.name for g in self.excluded),
        }
        if self.locally_resolved:
            key["locally_resolved"] = sorted(
                f"{g.path.name}:{g.scored_as}" for g in self.locally_resolved
            )
        return key

    def to_dict(self) -> dict:
        return {
            "target_species": self.target_species,
            "min_ani": self.min_ani,
            "n_scored_targets": len(self.targets),
            "n_scored_neighbors": len(self.neighbors),
            "reclassified": [g.to_dict() for g in self.reclassified],
            "excluded": [g.to_dict() for g in self.excluded],
            "unchecked": [g.to_dict() for g in self.unchecked],
            "locally_resolved": [g.to_dict() for g in self.locally_resolved],
            "notes": list(self.notes),
        }


def classify_genome(
    path: Path,
    folder: str,
    identity: dict | None,
    target_species: str,
    min_ani: float,
) -> GenomeIdentity:
    accession = accession_from_path(path)
    if accession is None:
        return GenomeIdentity(path, folder, None, None, None, None, folder,
                              "not checked: no NCBI accession in filename")
    if not identity or not identity.get("found"):
        reason = "not checked: no NCBI report" if identity else "not checked: NCBI unavailable"
        return GenomeIdentity(path, folder, accession, None, None, None, folder, reason)
    status = identity.get("taxonomy_check_status")
    species = identity.get("best_match_species")
    ani = identity.get("best_match_ani")
    ani = float(ani) if ani is not None else None
    if status is None:
        return GenomeIdentity(path, folder, accession, None, species, ani, folder,
                              "not checked: NCBI report has no ANI taxonomy check")
    target = target_taxon(target_species)
    if status != "OK":
        if len(target.split()) == 1:
            return _classify_by_genus(path, folder, accession, status, species, ani,
                                      identity, target)
        return GenomeIdentity(path, folder, accession, status, species, ani, None,
                              f"taxonomy check {status}")
    if str(identity.get("match_status") or "").startswith("below_threshold"):
        # The best match is under NCBI's species ANI threshold, so it only names the
        # nearest other species (e.g. a type strain, never compared with itself).
        # Status OK means NCBI accepts the submitted species.
        submitted = species_binomial(identity.get("submitted_species"))
        nearest = f"nearest other species {species} at {ani:g}%" if species and ani is not None \
            else "no species-level ANI match"
        if submitted is None:
            return GenomeIdentity(path, folder, accession, status, None, None, None,
                                  f"below NCBI ANI threshold ({nearest}); no submitted species")
        return GenomeIdentity(path, folder, accession, status, submitted, None,
                              "target" if in_target_taxon(submitted, target) else "neighbor",
                              f"submitted species {submitted}, accepted by NCBI "
                              f"(below species ANI threshold: {nearest})")
    if species is None or ani is None:
        return GenomeIdentity(path, folder, accession, status, species, ani, None,
                              "taxonomy check OK but no best ANI match reported")
    if not in_target_taxon(species, target):
        # Its best match is outside the target, so it is even further from it.
        return GenomeIdentity(path, folder, accession, status, species, ani, "neighbor",
                              f"ANI best match {species}")
    if len(target.split()) >= 2 and ani < min_ani:
        return GenomeIdentity(path, folder, accession, status, species, ani, None,
                              f"borderline ANI: best match {species} at {ani:g}% < {min_ani:g}%")
    return GenomeIdentity(path, folder, accession, status, species, ani, "target",
                          f"ANI best match {species}")


def _classify_by_genus(
    path: Path,
    folder: str,
    accession: str,
    status: str,
    species: str | None,
    ani: float | None,
    identity: dict,
    target: str,
) -> GenomeIdentity:
    """Failed/Inconclusive under a genus target: only the species call is in doubt."""
    submitted = species_binomial(identity.get("submitted_species"))
    calls = {name.split()[0] for name in (species, submitted) if name}
    if not calls:
        return GenomeIdentity(path, folder, accession, status, species, ani, folder,
                              f"taxonomy check {status}; no species reported, folder label kept")
    roles = {"target" if genus == target else "neighbor" for genus in calls}
    if len(roles) > 1:
        return GenomeIdentity(path, folder, accession, status, species, ani, None,
                              f"taxonomy check {status}; best match {species} and submitted "
                              f"{submitted} disagree on genus {target}")
    genus = species.split()[0] if species else submitted.split()[0]
    return GenomeIdentity(path, folder, accession, status, species, ani, roles.pop(),
                          f"taxonomy check {status}, but genus {genus} is certain")


def classify_panels(
    targets: Sequence[Path],
    neighbors: Sequence[Path],
    reports: dict[str, dict],
    target_species: str,
    min_ani: float,
) -> PanelIdentity:
    genomes = [
        classify_genome(path, folder, reports.get(accession_from_path(path) or ""),
                        target_species, min_ani)
        for folder, paths in (("target", targets), ("neighbor", neighbors))
        for path in paths
    ]
    return PanelIdentity(tuple(genomes), target_species, float(min_ani))


def run_identity_check(
    targets: Sequence[Path],
    neighbors: Sequence[Path],
    cfg: dict,
    cache_dir: Path,
) -> PanelIdentity | None:
    """Classify panels per ``cfg["identity_check"]``; None when disabled."""
    settings = cfg.get("identity_check") or {}
    if not settings.get("enabled", False):
        return None
    target_species = str(settings.get("target_species") or "").strip()
    if target_taxon(target_species) is None:
        from .legacy_pipeline import PipelineError

        raise PipelineError(
            "The identity check is on, but no species name is set.",
            "Enter a genus or species, such as Clavibacter or Zymoseptoria tritici, or turn the identity check off.",
        )
    min_ani = float(settings.get("min_ani", 96.0))
    accessions = [accession_from_path(path) for path in [*targets, *neighbors]]
    reports = fetch_identity_reports(
        [a for a in accessions if a], Path(cache_dir) / "ncbi_identity.json",
    )
    panel = classify_panels(targets, neighbors, reports, target_species, min_ani)
    local = settings.get("local_check") or {}
    if local.get("enabled", False):
        from .local_identity import apply_local_check

        from .cpu_limit import worker_count

        threads = worker_count(cfg.get("resources"), "threads")
        panel = apply_local_check(panel, local, Path(cache_dir), threads=threads)
    return panel
