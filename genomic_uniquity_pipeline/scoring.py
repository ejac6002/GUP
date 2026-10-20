#scoring.py - weighted scoring and ranking of discovered markers

from __future__ import annotations
from .models import Marker

def triangular(value: float, low: float, ideal: float, high: float) -> float:
    if value <= low or value >= high: return 0.0
    if value == ideal: return 1.0
    return (value - low)/(ideal - low) if value < ideal else (high - value)/(high - ideal)

def score_marker(marker: Marker, cfg: dict) -> Marker:
    w = cfg["weights"]
    length_score = triangular(marker.length_bp, cfg["length"]["min"], cfg["length"]["ideal"], cfg["length"]["max"])
    gc_pct = marker.gc_content * 100 if marker.gc_content <= 1 else marker.gc_content
    gc_score = triangular(gc_pct, cfg["gc"]["min"], cfg["gc"]["ideal"], cfg["gc"]["max"])
    map_score = max(0.0, min(1.0, marker.kmer_mappability_score or 0.0))
    target_score = max(0.0, min(1.0, marker.presence_fraction_targets or 0.0))
    blast_score = (1.0 / (1.0 + marker.blast_off_target_hits)
                   if marker.blast_off_target_hits is not None else 1.0)
    neighbor_score = (0.0 if marker.presence_in_neighbors is None
                      else 1.0 if not marker.presence_in_neighbors else 0.0)
    components = {"length": length_score,
                  "gc": gc_score,
                  "mappability": map_score,
                  "target_presence": target_score,
                  "blast": blast_score,
                  "neighbor_absence": neighbor_score
                  }
    denom = sum(w.values()) or 1.0
    marker.score = 100.0 * sum(w[name] * components[name] for name in components) / denom
    marker.score_components = components
    return marker

def rank_markers(markers: list[Marker], cfg: dict) -> list[Marker]:
    return sorted((score_marker(m, cfg) for m in markers), key = lambda m: (-(m.score or 0), m.marker_id))
