#guppy.py - Guppy, G.U.P.'s machine-learning model: learns which primer pairs are likely to pass, so regions can be ranked before SeqKit.

from __future__ import annotations
import argparse, csv, datetime as dt, json, math, os
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path

import joblib
import numpy as np
from scipy.special import logit, ndtr
from sklearn import __version__ as sklearn_version
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .training_log import FEATURE_FIELDS, training_row

MODEL_TYPES = ("logistic", "boosted", "two_head")
# Automatic ranking trains and loads this model. Logistic and two_head stay CLI options.
DEFAULT_MODEL_TYPE = "boosted"
DEFAULT_MODEL_PATH = "source/src/models/guppy.joblib"
DEFAULT_TRAINING_PATH = "source/data/training_data.tsv"
# (filters.min_target_sensitivity, filters.max_blast_hits) used to relabel rows when no config is given.
DEFAULT_THRESHOLDS = (0.99, 0)
# Sensitivity is clipped to this distance from 0 and 1 before taking its logit.
SENSITIVITY_CLIP = 0.001
# Required margin over the Primer3-penalty ordering before the model is worth using.
MIN_AUC_GAIN = 0.05
# Simulated cuts: each run keeps this share of the regions it actually tested.
KEEP_FRACTIONS = (0.5, 0.75)
# Share of slots a run reserves for Primer3 penalty (guppy.penalty_slots / max_candidates).
DEFAULT_PENALTY_SHARE = 0.25
# A feature counts as unfamiliar beyond the training range widened by this share of its span.
NOVELTY_MARGIN = 0.1
# Features fixed by Primer3 on the marker; mappability and MUP presence shift with the panels.
PAIR_FIELDS = [f for f in FEATURE_FIELDS if f not in ("mappability_mean", "mup_conservation_pct")]
# These are stored in the log as raw numbers and shown to the model as distance from the
# ideals of the run that produced them. Conservation, mappability, penalty, and has_probe
# are already on a shared scale.
CENTERED_FIELDS = {
    "marker_gc": "gc",
    "template_gc": "gc",
    "left_gc": "gc",
    "right_gc": "gc",
    "left_tm": "primer_tm",
    "right_tm": "primer_tm",
    "internal_tm": "probe_tm",
    "mup_length": "length",
    "amplicon_length": "product",
}


@dataclass(frozen=True)
class DesignIdeals:
    """Assay targets a run asked Primer3 and the filters to aim for."""

    gc: float = 70.0
    primer_tm: float = 62.0
    probe_tm: float = 70.0
    length: float = 300.0
    product: float = 150.0


# The training log has no per-row ideals. Nearly every row is Clavibacter under these targets.
TRAINING_IDEALS = DesignIdeals()


def ideals_from_config(cfg: dict) -> DesignIdeals:
    """Ideals from the pipeline config a run is about to score."""
    scoring = cfg.get("scoring") or {}
    primer = cfg.get("primer3") or {}
    gc = (scoring.get("gc") or {}).get("ideal")
    length = (scoring.get("length") or {}).get("ideal")
    product = primer.get("product_range") or [100, 200]
    product_ideal = (
        (float(product[0]) + float(product[1])) / 2.0 if len(product) == 2 else TRAINING_IDEALS.product
    )
    return DesignIdeals(
        gc=float(TRAINING_IDEALS.gc if gc is None else gc),
        primer_tm=float(primer.get("opt_tm", TRAINING_IDEALS.primer_tm)),
        probe_tm=float(primer.get("probe_opt_tm", TRAINING_IDEALS.probe_tm)),
        length=float(TRAINING_IDEALS.length if length is None else length),
        product=product_ideal,
    )


def center_features(row: dict, ideals: DesignIdeals) -> dict:
    """Copy ``row`` with GC, temperature, and length expressed as distance from ``ideals``."""
    centered = dict(row)
    for field, anchor in CENTERED_FIELDS.items():
        value = _float(centered.get(field))
        if math.isnan(value):
            continue
        centered[field] = value - getattr(ideals, anchor)
    return centered


def _float(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def marker_key(template_id: str) -> str:
    """Marker coordinates without the per-run region_N prefix, so a marker groups across runs."""
    return str(template_id or "").split("|", 1)[-1]


def read_training_rows(path: Path) -> list[dict]:
    with Path(path).open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def specific_label(row: dict, max_blast_hits: float | None) -> int | None:
    """1 if the pair hit no neighbor and stayed within the BLAST limit; None when that wasn't measured."""
    off_target = _float(row.get("off_target_count"))
    if off_target > 0:
        return 0
    if math.isnan(off_target):
        return None
    if max_blast_hits is None:
        return 1
    blast = _float(row.get("blast_off_target_hits"))
    if math.isnan(blast):
        return None
    return int(blast <= max_blast_hits)


def relabel(row: dict, min_sensitivity: float, max_blast_hits: float | None) -> int | None:
    """Pass recomputed from the logged exact-match sensitivity and hit counts, so runs with other thresholds agree."""
    sensitivity = _float(row.get("strict_sensitivity"))
    if math.isnan(sensitivity):
        return None
    specific = specific_label(row, max_blast_hits)
    if sensitivity < min_sensitivity or specific == 0:
        return 0
    return specific


def select_rows(
    rows: Iterable[dict],
    fingerprints: Sequence[str] | None = None,
    target_label: str | None = None,
    thresholds: tuple[float, float | None] | None = None,
) -> list[dict]:
    """Rows usable for training: matching filters, a pass label, no SeqKit errors, no duplicates.

    With ``thresholds`` the logged pass label is replaced by ``relabel``; rows it can't decide are dropped.
    A primer pair logged by several runs keeps only its most recent row, so a label that changed
    with the panels or BLAST database replaces the stale one instead of contradicting it.
    """
    wanted = set(fingerprints or ())
    latest: dict[tuple, tuple[tuple[str, int], dict]] = {}
    for index, row in enumerate(rows):
        if wanted and row.get("design_fingerprint") not in wanted:
            continue
        if target_label and row.get("target_label") != target_label:
            continue
        if _float(row.get("test_errors")) > 0:
            continue
        if thresholds is not None:
            label = relabel(row, *thresholds)
            if label is None:
                continue
            row = {**row, "pass": str(label)}
        elif row.get("pass") not in ("0", "1"):
            continue
        key = (marker_key(row.get("template_id")), tuple(row.get(f, "") for f in PAIR_FIELDS))
        order = (row.get("logged_at") or "", index)
        if key not in latest or order >= latest[key][0]:
            latest[key] = (order, row)
    return [row for _, row in sorted(latest.values(), key=lambda item: item[0][1])]


def feature_matrix(rows: Sequence[dict], ideals: DesignIdeals | None = None) -> np.ndarray:
    if ideals is not None:
        rows = [center_features(row, ideals) for row in rows]
    return np.array([[_float(row.get(f)) for f in FEATURE_FIELDS] for row in rows], dtype=float)


class FillEmptyColumns(BaseEstimator, TransformerMixin):
    """Zero the features that had no values at fit time; histogram boosting cannot bin them."""

    def fit(self, X, y=None):
        self.empty_ = np.isnan(np.asarray(X, dtype=float)).all(axis=0)
        return self

    def transform(self, X):
        X = np.array(X, dtype=float, copy=True)
        X[:, self.empty_] = 0.0
        return X


def build_model(model_type: str = DEFAULT_MODEL_TYPE):
    if model_type == "logistic":
        return make_pipeline(
            SimpleImputer(strategy="median", keep_empty_features=True),
            StandardScaler(),
            LogisticRegression(class_weight="balanced", max_iter=2000),
        )
    if model_type == "boosted":
        return make_pipeline(FillEmptyColumns(), HistGradientBoostingClassifier(
            max_depth=3, learning_rate=0.05, max_iter=200,
            class_weight="balanced", random_state=0,
        ))
    raise ValueError(f"model_type must be one of {MODEL_TYPES}, got {model_type!r}")


def _sensitivity_logit(rows: Sequence[dict]) -> np.ndarray:
    values = np.array([_float(row.get("strict_sensitivity")) for row in rows], dtype=float)
    return logit(np.clip(values, SENSITIVITY_CLIP, 1 - SENSITIVITY_CLIP))


def _build_regressor():
    return make_pipeline(
        FillEmptyColumns(),
        HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05, max_iter=200, random_state=0),
    )


class TwoHeadModel:
    """P(pass) = P(sensitivity clears the threshold) x P(no neighbor or BLAST hits).

    The sensitivity head regresses logit(exact-match sensitivity); its held-out error turns a predicted
    value into the chance of clearing the threshold, so a predicted near-miss keeps partial credit.
    The specificity head is a classifier trained only on rows where off-target hits were measured.
    """

    def __init__(self, min_sensitivity: float, max_blast_hits: float | None):
        self.min_sensitivity = min_sensitivity
        self.max_blast_hits = max_blast_hits

    def fit(self, X: np.ndarray, rows: Sequence[dict], groups: np.ndarray) -> "TwoHeadModel":
        y = _sensitivity_logit(rows)
        self.sensitivity = _build_regressor().fit(X, y)
        k = min(5, len(set(groups.tolist())))
        held_out = (
            cross_val_predict(_build_regressor(), X, y, groups=groups, cv=GroupKFold(n_splits=k))
            if k >= 2 else self.sensitivity.predict(X)
        )
        self.sigma = max(float(np.std(y - held_out)), 1e-3)
        specific = np.array([
            math.nan if (label := specific_label(row, self.max_blast_hits)) is None else label
            for row in rows
        ])
        known = ~np.isnan(specific)
        self.specific_rate = float(specific[known].mean()) if known.any() else 1.0
        self.specificity = (
            build_model("logistic").fit(X[known], specific[known].astype(int))
            if len(set(specific[known].tolist())) == 2 else None
        )
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        threshold = logit(min(max(self.min_sensitivity, SENSITIVITY_CLIP), 1 - SENSITIVITY_CLIP))
        p_sensitive = ndtr((self.sensitivity.predict(X) - threshold) / self.sigma)
        p_specific = (
            self.specificity.predict_proba(X)[:, 1] if self.specificity is not None
            else np.full(len(X), self.specific_rate)
        )
        p = p_sensitive * p_specific
        return np.column_stack([1 - p, p])


def fit_model(
    model_type: str,
    X: np.ndarray,
    rows: Sequence[dict],
    groups: np.ndarray,
    thresholds: tuple[float, float | None] = DEFAULT_THRESHOLDS,
):
    if model_type == "two_head":
        return TwoHeadModel(*thresholds).fit(X, rows, groups)
    return build_model(model_type).fit(X, np.array([int(row["pass"]) for row in rows]))


def _auc(y: np.ndarray, scores: np.ndarray) -> float | None:
    mask = ~np.isnan(scores)
    if len(set(y[mask].tolist())) < 2:
        return None
    return float(roc_auc_score(y[mask], scores[mask]))


def _top_by_score(idx: np.ndarray, scores: np.ndarray, n: int) -> list[int]:
    return idx[np.argsort(-scores[idx], kind="stable")[:n]].tolist()


def kept_passing(
    y: np.ndarray,
    guppy_scores: np.ndarray,
    penalty: np.ndarray,
    run_groups: np.ndarray,
    *,
    penalty_share: float = DEFAULT_PENALTY_SHARE,
    fractions: Sequence[float] = KEEP_FRACTIONS,
) -> dict[str, dict[str, float]]:
    """Share of passing pairs still tested if each run could only test a fraction of its regions.

    Compares Guppy alone, Guppy with ``penalty_share`` of the slots reserved for the best
    remaining penalty (what a run actually does), and Primer3 penalty alone.
    """
    result: dict[str, dict[str, float]] = {}
    for fraction in fractions:
        kept = {"guppy": 0, "guppy_plus_penalty": 0, "penalty": 0}
        total = 0
        for run in sorted(set(run_groups.tolist())):
            idx = np.where(run_groups == run)[0]
            if not y[idx].any():
                continue
            total += int(y[idx].sum())
            n = max(1, round(fraction * len(idx)))
            by_penalty = _top_by_score(idx, -penalty, len(idx))
            kept["guppy"] += int(y[_top_by_score(idx, guppy_scores, n)].sum())
            kept["penalty"] += int(y[by_penalty[:n]].sum())
            reserved = round(n * penalty_share)
            mixed = _top_by_score(idx, guppy_scores, n - reserved)
            mixed += [i for i in by_penalty if i not in mixed][:reserved]
            kept["guppy_plus_penalty"] += int(y[mixed].sum())
        if total:
            result[f"{round(fraction * 100)}%"] = {k: v / total for k, v in kept.items()}
    return result


def evaluate(
    rows: Sequence[dict],
    model_type: str = DEFAULT_MODEL_TYPE,
    folds: int = 5,
    penalty_share: float = DEFAULT_PENALTY_SHARE,
    thresholds: tuple[float, float | None] = DEFAULT_THRESHOLDS,
    ideals: DesignIdeals | None = None,
) -> dict:
    """Cross-validated AUC with whole markers held out, next to the Primer3-penalty baseline,
    plus how many passing pairs each ranking would keep under a tighter cut."""
    X = feature_matrix(rows, ideals)
    y = np.array([int(row["pass"]) for row in rows])
    groups = np.array([marker_key(row.get("template_id")) for row in rows])
    n_groups = len(set(groups.tolist()))
    positives = int(y.sum())
    metrics: dict = {
        "rows": len(rows), "passing": positives, "markers": n_groups,
        "cv_auc": None, "penalty_auc": _auc(y, -X[:, FEATURE_FIELDS.index("penalty")]),
    }
    k = min(folds, n_groups, positives, len(rows) - positives)
    if k < 2:
        metrics["note"] = "too few markers or too few passing/failing rows to cross-validate"
        return metrics
    cv = StratifiedGroupKFold(n_splits=k, shuffle=True, random_state=0)
    oof = np.full(len(rows), math.nan)
    for train_idx, test_idx in cv.split(X, y, groups):
        model = fit_model(
            model_type, X[train_idx], [rows[i] for i in train_idx], groups[train_idx], thresholds,
        )
        oof[test_idx] = model.predict_proba(X[test_idx])[:, 1]
    metrics["cv_auc"] = _auc(y, oof)
    metrics["folds"] = k
    runs = np.array([row.get("design_fingerprint", "") for row in rows])
    metrics["penalty_share"] = penalty_share
    metrics["kept_passing"] = kept_passing(
        y, oof, X[:, FEATURE_FIELDS.index("penalty")], runs, penalty_share=penalty_share,
    )
    return metrics


def recommendation(metrics: dict) -> str:
    cv, base = metrics.get("cv_auc"), metrics.get("penalty_auc")
    if cv is None:
        return "not enough data to judge; keep ranking by Primer3 penalty"
    if base is not None and cv < base + MIN_AUC_GAIN:
        return (f"model does not beat the penalty ordering by {MIN_AUC_GAIN:g} AUC; "
                "keep ranking by Primer3 penalty")
    loses = [
        cut for cut, kept in (metrics.get("kept_passing") or {}).items()
        if kept["guppy_plus_penalty"] < kept["penalty"]
    ]
    if loses:
        return (f"Guppy with reserved penalty slots would drop more passing pairs than penalty "
                f"alone when keeping {', '.join(loses)} of regions; keep ranking by Primer3 penalty")
    return "model beats the penalty ordering and keeps more passing pairs; safe to try for region selection"


def feature_ranges(X: np.ndarray) -> dict[str, list[float]]:
    """Lowest and highest training value per feature (features with no values are skipped)."""
    ranges: dict[str, list[float]] = {}
    for i, name in enumerate(FEATURE_FIELDS):
        column = X[:, i][~np.isnan(X[:, i])]
        if column.size:
            ranges[name] = [float(column.min()), float(column.max())]
    return ranges


def _bundle_ideals(bundle: dict) -> DesignIdeals | None:
    raw = bundle.get("ideals")
    if not isinstance(raw, dict):
        return None
    return DesignIdeals(**{field: float(raw[field]) for field in DesignIdeals.__dataclass_fields__ if field in raw})


def novel_features(bundle: dict, feature_row: dict, ideals: DesignIdeals | None = None) -> list[str]:
    """Features of one pair outside what Guppy was trained on (range widened by NOVELTY_MARGIN).

    A relative model compares the distance from this run's ideals, so a virus pair
    that hits its own GC target is not unfamiliar just because that target is 45%.
    """
    if bundle.get("feature_space") == "relative":
        feature_row = center_features(feature_row, ideals or _bundle_ideals(bundle) or TRAINING_IDEALS)
    unusual: list[str] = []
    for name, (low, high) in (bundle.get("feature_ranges") or {}).items():
        value = _float(feature_row.get(name))
        if math.isnan(value):
            continue
        margin = NOVELTY_MARGIN * (high - low)
        if value < low - margin or value > high + margin:
            unusual.append(name)
    return unusual


def feature_weights(bundle: dict) -> list[tuple[str, float]]:
    """Standardised logistic coefficients (positive = more likely to pass); empty for boosted."""
    model = bundle["model"]
    if bundle.get("model_type") != "logistic":
        return []
    coefs = model[-1].coef_[0]
    return sorted(zip(bundle["features"], coefs.tolist()), key=lambda item: -abs(item[1]))


def train(
    training_tsv: Path,
    model_path: Path,
    *,
    fingerprints: Sequence[str] | None = None,
    target_label: str | None = None,
    model_type: str = DEFAULT_MODEL_TYPE,
    min_rows: int = 30,
    penalty_share: float = DEFAULT_PENALTY_SHARE,
    thresholds: tuple[float, float | None] | None = None,
) -> dict:
    """Train and save a model; ``thresholds`` relabels rows (two_head always relabels)."""
    if thresholds is None and model_type == "two_head":
        thresholds = DEFAULT_THRESHOLDS
    rows = select_rows(read_training_rows(training_tsv), fingerprints, target_label, thresholds)
    ideals = TRAINING_IDEALS
    metrics = (
        evaluate(rows, model_type, penalty_share=penalty_share,
                 thresholds=thresholds or DEFAULT_THRESHOLDS, ideals=ideals) if rows
        else {"rows": 0, "passing": 0, "markers": 0}
    )
    metrics["recommendation"] = recommendation(metrics)
    y = [int(row["pass"]) for row in rows]
    if len(rows) < min_rows or len(set(y)) < 2:
        metrics["saved"] = False
        metrics["recommendation"] = (
            f"only {len(rows)} usable row(s) with {sum(y)} passing; need ≥{min_rows} "
            "with both outcomes. Model not saved."
        )
        return metrics
    X = feature_matrix(rows, ideals)
    groups = np.array([marker_key(row.get("template_id")) for row in rows])
    model = fit_model(model_type, X, rows, groups, thresholds or DEFAULT_THRESHOLDS)
    bundle = {
        "model": model,
        "model_type": model_type,
        "feature_space": "relative",
        "ideals": asdict(ideals),
        "thresholds": list(thresholds) if thresholds else None,
        "features": list(FEATURE_FIELDS),
        "feature_ranges": feature_ranges(X),
        "trained_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "training_tsv": str(training_tsv),
        "fingerprints": list(fingerprints or ()),
        "target_label": target_label,
        "metrics": metrics,
        "sklearn_version": sklearn_version,
    }
    model_path.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(bundle, model_path)
    metrics["saved"] = True
    metrics["weights"] = feature_weights(bundle)
    return metrics


def load_model(model_path: Path) -> dict:
    bundle = joblib.load(model_path)
    if bundle.get("features") != list(FEATURE_FIELDS):
        raise ValueError(
            f"{model_path} was trained on different features; retrain it with "
            "`python -m genomic_uniquity_pipeline.guppy train`"
        )
    return bundle


def primer_feature_row(primer, marker=None) -> dict:
    """Features for a Primer3 pair (and its marker) before testing, computed like the training log."""
    row = {("amplicon_length" if k == "product_size" else k): v for k, v in asdict(primer).items()}
    seq = primer.template_sequence or ""
    row["template_gc_content"] = (seq.count("G") + seq.count("C")) / len(seq) if seq else ""
    if marker is not None:
        row.update({
            "start_pos": marker.start_pos, "end_pos": marker.end_pos,
            "mup_length": marker.length_bp, "sequence": marker.sequence,
            "mappability_mean": marker.kmer_mappability_score,
        })
    full = training_row(row, run_id="", fingerprint="", target_label="", logged_at="")
    return {f: full[f] for f in FEATURE_FIELDS}


def pass_probability(
    bundle: dict, feature_rows: Sequence[dict], ideals: DesignIdeals | None = None,
) -> list[float]:
    if not feature_rows:
        return []
    matrix_ideals = None
    if bundle.get("feature_space") == "relative":
        matrix_ideals = ideals or _bundle_ideals(bundle) or TRAINING_IDEALS
    return bundle["model"].predict_proba(feature_matrix(feature_rows, matrix_ideals))[:, 1].tolist()


def design_groups(rows: Iterable[dict]) -> list[dict]:
    """One summary per (design fingerprint, target label), oldest first."""
    groups: dict[tuple[str, str], dict] = defaultdict(
        lambda: {"rows": 0, "passing": 0, "runs": set(), "first_logged": ""}
    )
    for row in rows:
        g = groups[(row.get("design_fingerprint", ""), row.get("target_label", ""))]
        g["rows"] += 1
        g["passing"] += row.get("pass") == "1"
        g["runs"].add(row.get("run_id", ""))
        logged = row.get("logged_at", "")
        g["first_logged"] = min(g["first_logged"] or logged, logged)
    return [
        {"fingerprint": fp, "target_label": label, "rows": g["rows"], "passing": g["passing"],
         "runs": sorted(g["runs"]), "first_logged": g["first_logged"]}
        for (fp, label), g in sorted(groups.items(), key=lambda item: item[1]["first_logged"])
    ]


def thresholds_from_config(cfg: dict) -> tuple[float, float | None]:
    """(min_target_sensitivity, max_blast_hits) from a pipeline config, with the pipeline's defaults."""
    filters = cfg.get("filters") or {}
    max_blast = filters.get("max_blast_hits")
    return (float(filters.get("min_target_sensitivity", 1.0)),
            None if max_blast is None else float(max_blast))


def config_thresholds(config_path: Path) -> tuple[float, float | None]:
    """(min_target_sensitivity, max_blast_hits) from a pipeline config, with the pipeline's defaults."""
    return thresholds_from_config(json.loads(Path(config_path).read_text()))


def _file_mtime(path: Path) -> float:
    try:
        return path.stat().st_mtime
    except OSError:
        return 0.0


def _saved_thresholds(bundle: dict) -> tuple[float, float | None] | None:
    raw = bundle.get("thresholds")
    if not isinstance(raw, (list, tuple)) or not raw:
        return None
    blast = raw[1] if len(raw) > 1 else None
    return (float(raw[0]), None if blast is None else float(blast))


def model_needs_training(
    model_path: Path,
    training_path: Path,
    thresholds: tuple[float, float | None] | None = None,
) -> bool:
    """True when the boosted model is missing, stale, or trained on other pass gates."""
    if not training_path.is_file():
        return False
    if not model_path.is_file():
        return True
    try:
        bundle = load_model(model_path)
    except Exception:
        return True
    if bundle.get("model_type") != DEFAULT_MODEL_TYPE:
        return True
    if _file_mtime(training_path) > _file_mtime(model_path):
        return True
    if thresholds is not None and _saved_thresholds(bundle) != thresholds:
        return True
    return False


def ensure_boosted_model(
    model_path: Path,
    training_path: Path,
    *,
    thresholds: tuple[float, float | None] | None = None,
    penalty_share: float = DEFAULT_PENALTY_SHARE,
) -> str:
    """Train a boosted model from the log when ranking needs a current one.

    Returns a short status line. An empty string means the existing model is already current.
    A failed or undersized train leaves any earlier model file in place.
    """
    model_path = Path(model_path)
    training_path = Path(training_path)
    if not model_needs_training(model_path, training_path, thresholds):
        return ""
    if not training_path.is_file():
        return ""
    try:
        metrics = train(
            training_path, model_path, model_type=DEFAULT_MODEL_TYPE,
            penalty_share=penalty_share, thresholds=thresholds,
        )
    except Exception as exc:
        return f"Guppy: could not train ({exc})"
    if metrics.get("saved"):
        return (
            f"Guppy: trained boosted model on {metrics['rows']} row(s) "
            f"({metrics['passing']} passing)"
        )
    return f"Guppy: {metrics.get('recommendation') or 'model not saved'}"


def _fmt(value) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def main(argv: Sequence[str] | None = None) -> None:
    # joblib's physical-core probe fails under restricted sysctl access and only warns.
    os.environ.setdefault("LOKY_MAX_CPU_COUNT", str(os.cpu_count() or 1))
    p = argparse.ArgumentParser(description="Guppy: G.U.P. pass-probability model")
    sub = p.add_subparsers(dest="command", required=True)
    g = sub.add_parser("groups", help="List design fingerprints in the training log")
    g.add_argument("training_tsv", type=Path)
    t = sub.add_parser("train", help="Cross-validate, compare with Primer3 penalty, and save")
    t.add_argument("training_tsv", type=Path)
    t.add_argument("--out", type=Path, required=True)
    t.add_argument("--fingerprint", action="append", default=[],
                   help="Train only on rows with this design fingerprint (repeatable)")
    t.add_argument("--target-label")
    t.add_argument("--model", choices=MODEL_TYPES, default=DEFAULT_MODEL_TYPE)
    t.add_argument("--config", type=Path,
                   help="Relabel rows against this pipeline config's min_target_sensitivity and "
                        "max_blast_hits instead of trusting each run's logged pass")
    t.add_argument("--min-rows", type=int, default=30)
    t.add_argument("--penalty-share", type=float, default=DEFAULT_PENALTY_SHARE,
                   help="Share of slots reserved for Primer3 penalty "
                        "(guppy.penalty_slots / max_candidates; default 0.25 = 25 of 100)")
    args = p.parse_args(argv)

    if args.command == "groups":
        for item in design_groups(read_training_rows(args.training_tsv)):
            print(f"{item['fingerprint']}  {item['target_label']:<16} rows={item['rows']:<4} "
                  f"passing={item['passing']:<4} runs={', '.join(item['runs'])}")
        return

    if args.config:
        from .training_pool import pull_training_pool
        pool_note = pull_training_pool(json.loads(Path(args.config).read_text()), args.training_tsv)
        if pool_note:
            print(pool_note)

    metrics = train(
        args.training_tsv, args.out, fingerprints=args.fingerprint,
        target_label=args.target_label, model_type=args.model, min_rows=args.min_rows,
        penalty_share=args.penalty_share,
        thresholds=config_thresholds(args.config) if args.config else None,
    )
    print(f"usable rows: {metrics['rows']} ({metrics['passing']} passing) "
          f"across {metrics['markers']} marker(s)")
    print(f"cross-validated AUC ({args.model}): {_fmt(metrics.get('cv_auc'))}")
    print(f"Primer3 penalty AUC (baseline):  {_fmt(metrics.get('penalty_auc'))}")
    if metrics.get("note"):
        print(f"note: {metrics['note']}")
    if metrics.get("kept_passing"):
        print("passing pairs still tested if each run kept only part of its regions "
              "(Guppy scored on markers it never saw):")
        print(f"  {'kept':>5}  {'Guppy':>6}  {'Guppy+penalty slots':>19}  {'penalty':>7}")
        for cut, kept in metrics["kept_passing"].items():
            print(f"  {cut:>5}  {kept['guppy']:>6.0%}  {kept['guppy_plus_penalty']:>19.0%}  "
                  f"{kept['penalty']:>7.0%}")
    for name, weight in metrics.get("weights") or []:
        print(f"  {name:<18} {weight:+.3f}")
    print(metrics["recommendation"])
    if metrics.get("saved"):
        print(f"saved model to {args.out}")


if __name__ == "__main__":
    # Saved models must reference this module by its package path, not __main__, to load in the pipeline.
    from genomic_uniquity_pipeline.guppy import main as package_main
    package_main()
