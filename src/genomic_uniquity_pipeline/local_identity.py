#local_identity.py - second identity check, run locally with skani, for genomes NCBI could not place.
#
# Queries are the genomes the NCBI check excluded or could not check. References are panel
# genomes NCBI confirmed (taxonomy check OK, with a species). Each query's best reference by
# ANI, over at least min_align_fraction % of the query, decides how it is scored:
#   ANI >= min_ani (species level, default 95%)  -> scored by that reference's species
#     (a species target also needs the identity_check.min_ani threshold for a target call)
#   below that, or no reference aligned        -> NCBI outcome kept, with the local result noted
from __future__ import annotations

import csv
import hashlib
import json
import logging
import shutil
import subprocess
import tempfile
from dataclasses import replace
from pathlib import Path
from typing import Callable, Sequence

from .identity_check import GenomeIdentity, PanelIdentity, in_target_taxon, target_taxon

DEFAULT_MIN_ANI = 95.0
DEFAULT_MIN_ALIGN_FRACTION = 50.0
DEFAULT_REFS_PER_SPECIES = 10
CACHE_NAME = "local_identity.json"

# (query paths, reference paths, threads) -> skani hits: ref, query, ani, af_query, af_ref
SkaniRunner = Callable[[Sequence[Path], Sequence[Path], int], list[dict]]


def needs_local_check(genome: GenomeIdentity) -> bool:
    return genome.scored_as is None or genome.status is None


def pick_references(genomes: Sequence[GenomeIdentity], per_species: int) -> dict[Path, str]:
    """NCBI-confirmed genomes as ``path -> species``, at most ``per_species`` each (RefSeq first)."""
    by_species: dict[str, list[GenomeIdentity]] = {}
    for genome in genomes:
        if genome.status == "OK" and genome.scored_as is not None and genome.species:
            by_species.setdefault(genome.species, []).append(genome)
    references: dict[Path, str] = {}
    for species, members in sorted(by_species.items()):
        members.sort(key=lambda g: (not g.path.name.startswith("GCF_"), g.path.name))
        for genome in members[: max(1, int(per_species))]:
            references[genome.path] = species
    return references


def run_skani(
    queries: Sequence[Path], references: Sequence[Path], threads: int, *, skani: str = "skani",
) -> list[dict]:
    with tempfile.TemporaryDirectory(prefix="gup_skani_") as tmp:
        query_list, ref_list, out = Path(tmp, "queries.txt"), Path(tmp, "refs.txt"), Path(tmp, "out.tsv")
        query_list.write_text("".join(f"{path}\n" for path in queries), encoding="utf-8")
        ref_list.write_text("".join(f"{path}\n" for path in references), encoding="utf-8")
        subprocess.run(
            [skani, "dist", "--ql", str(query_list), "--rl", str(ref_list),
             "-t", str(max(1, threads)), "-o", str(out)],
            check=True, capture_output=True, text=True, timeout=3600,
        )
        with out.open(newline="", encoding="utf-8") as fh:
            return [
                {"ref": row["Ref_file"], "query": row["Query_file"], "ani": float(row["ANI"]),
                 "af_query": float(row["Align_fraction_query"]),
                 "af_ref": float(row["Align_fraction_ref"])}
                for row in csv.DictReader(fh, delimiter="\t")
            ]


def best_hits(
    hits: Sequence[dict], references: dict[Path, str], min_align_fraction: float,
) -> dict[str, dict]:
    """query path -> best reference (highest ANI) aligned over ≥ ``min_align_fraction`` %."""
    species_by_ref = {str(path): species for path, species in references.items()}
    best: dict[str, dict] = {}
    for hit in hits:
        if hit["ref"] == hit["query"] or hit["af_query"] < min_align_fraction:
            continue
        species = species_by_ref.get(hit["ref"])
        if species is None:
            continue
        if hit["query"] not in best or hit["ani"] > best[hit["query"]]["ani"]:
            best[hit["query"]] = {
                "species": species, "ani": hit["ani"], "af": hit["af_query"],
                "reference": Path(hit["ref"]).name,
            }
    return best


def classify_locally(
    genome: GenomeIdentity,
    best: dict | None,
    target: str,
    *,
    min_ani: float,
    min_align_fraction: float,
    species_min_ani: float,
) -> GenomeIdentity:
    if best is None:
        return replace(genome, reason=(
            f"{genome.reason}; local ANI check: no confirmed panel genome aligned over "
            f"≥{min_align_fraction:g}% of it"
        ))
    local = {
        "local_species": best["species"], "local_ani": best["ani"],
        "local_af": best["af"], "local_reference": best["reference"],
    }
    is_target = in_target_taxon(best["species"], target)
    needed = max(min_ani, species_min_ani) if is_target and len(target.split()) >= 2 else min_ani
    match = (f"best match {best['species']} ({best['reference']}) at {best['ani']:g}% "
             f"over {best['af']:g}% of the genome")
    if best["ani"] < needed:
        return replace(genome, **local, reason=(
            f"{genome.reason}; local ANI check inconclusive: {match} (< {needed:g}%)"
        ))
    return replace(
        genome, **local, scored_as="target" if is_target else "neighbor", checked_locally=True,
        reason=f"local ANI check: {match}; NCBI: {genome.reason}",
    )


def _references_fingerprint(references: dict[Path, str]) -> str:
    text = "\n".join(sorted(f"{path.name}\t{species}" for path, species in references.items()))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _query_key(path: Path) -> str:
    return f"{path.name}:{path.stat().st_size}"


def _load_cache(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        logging.warning("local identity check: unreadable cache %s; recomputing", path)
        return {}


def apply_local_check(
    panel: PanelIdentity,
    settings: dict,
    cache_dir: Path,
    *,
    threads: int = 4,
    runner: SkaniRunner | None = None,
) -> PanelIdentity:
    """Re-check excluded and not-checked genomes with skani; NCBI results stand otherwise."""
    queries = [g for g in panel.genomes if needs_local_check(g)]
    if not queries:
        return panel

    def done(note: str, genomes: Sequence[GenomeIdentity] = panel.genomes) -> PanelIdentity:
        logging.info(note)
        return replace(panel, genomes=tuple(genomes), notes=(*panel.notes, note))

    min_ani = float(settings.get("min_ani", DEFAULT_MIN_ANI))
    min_af = float(settings.get("min_align_fraction", DEFAULT_MIN_ALIGN_FRACTION))
    references = pick_references(
        panel.genomes, int(settings.get("refs_per_species", DEFAULT_REFS_PER_SPECIES)),
    )
    if not references:
        return done("local identity check skipped: no NCBI-confirmed panel genomes to compare against")
    if runner is None:
        skani = shutil.which("skani")
        if skani is None:
            return done("local identity check skipped: skani not found on PATH")
        runner = lambda q, r, t: run_skani(q, r, t, skani=skani)  # noqa: E731

    cache_path = Path(cache_dir) / CACHE_NAME
    cache = _load_cache(cache_path)
    refs_key = _references_fingerprint(references)
    settings_key = f"{refs_key}:{min_af:g}"
    to_run = [
        g for g in queries
        if cache.get(_query_key(g.path), {}).get("settings") != settings_key
    ]
    if to_run:
        try:
            hits = runner([g.path for g in to_run], list(references), threads)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as exc:
            return done(f"local identity check failed ({exc}); NCBI results kept")
        found = best_hits(hits, references, min_af)
        for genome in to_run:
            cache[_query_key(genome.path)] = {
                "settings": settings_key, "best": found.get(str(genome.path)),
            }
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, indent=2, sort_keys=True), encoding="utf-8")

    target = target_taxon(panel.target_species) or panel.target_species
    updated = {
        g.path: classify_locally(
            g, cache[_query_key(g.path)]["best"], target,
            min_ani=min_ani, min_align_fraction=min_af, species_min_ani=panel.min_ani,
        )
        for g in queries
    }
    genomes = [updated.get(g.path, g) for g in panel.genomes]
    resolved = [updated[g.path] for g in queries if updated[g.path].checked_locally]
    n_target = sum(g.scored_as == "target" for g in resolved)
    return done(
        f"local identity check (skani vs {len(references)} NCBI-confirmed genome(s)): "
        f"{len(queries)} checked, {len(resolved)} resolved ({n_target} target, "
        f"{len(resolved) - n_target} neighbor), {len(queries) - len(resolved)} left as NCBI decided",
        genomes,
    )
