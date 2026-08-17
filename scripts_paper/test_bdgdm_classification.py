#!/usr/bin/env python3
"""
Evaluate recovery of BDGDM gene-dosage response classes on simulated data.

This script is intended for datasets created by
``generate_bdgdm_deconveil_datasets.py`` from the corrected simulator.

It fits the *actual BDGDM single-group model* gene-by-gene with NUTS, applies
the package's posterior classification logic, and compares the inferred
gene-dosage class with the known simulation truth.

Gene-level fits can be run concurrently with ``--gene-workers``. The script
also controls CmdStan chain concurrency with ``--parallel-chains`` through
a lightweight model proxy, so eight genes can be fitted concurrently while
limiting the number of active chains per gene.

Biological truth classes
------------------------
    DIG, DSG, DCG, HYPER, MIXED

UNC is not simulated as biological truth.  It is an inferential abstention
outcome and is evaluated through classification coverage and selective
accuracy.

Primary outputs
---------------
<output_dir>/
    gene_class_predictions.csv
    classification_metrics_by_replicate.csv
    classification_metrics_summary.csv
    per_class_metrics_by_replicate.csv
    per_class_metrics_summary.csv
    confusion_counts_by_replicate.csv
    confusion_row_normalized_by_replicate.csv
    class_frequencies_by_replicate.csv
    failed_fits.csv
    classification_config.json
    checkpoints/
    figures/
        confusion_matrix_diagnostic_pass.pdf
        per_class_f1_diagnostic_pass.pdf

Metrics are calculated independently within each simulation replicate and
then summarized across replicates.  Genes from different replicates are not
pooled before computing the manuscript metrics.

Expected package API
--------------------
    import bdgdm
    from bdgdm import fit_one_gene_bdgdm, BDGDMConfig
    from bdgdm.classify import ClassificationThresholds, classify_fit

The simulated input is single-group.  The same compiled single-group
CmdStanModel is therefore passed in both model slots of fit_one_gene_bdgdm;
the subtype model is never selected for these datasets.

Example
-------
python test_bdgdm_classification_updated.py \
    --benchmark-root parameter_recovery_test \
    --stan-file bdgdm/stan/bdgdm_single.stan \
    --output-dir class_recovery_test \
    --max-genes 20 \
    --iter-warmup 500 \
    --iter-sampling 500

For manuscript results, remove --max-genes and use the default
1000 warmup + 1000 retained NUTS iterations.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, is_dataclass
import json
import logging
import os
import math
import re
import time
from pathlib import Path
from typing import Any, Iterable, Mapping

import numpy as np
import pandas as pd
from cmdstanpy import CmdStanModel, cmdstan_path

import bdgdm
from bdgdm import fit_one_gene_bdgdm, BDGDMConfig
from bdgdm.classify import ClassificationThresholds, classify_fit


LOGGER = logging.getLogger("bdgdm_class_recovery")

BIOLOGICAL_CLASSES: tuple[str, ...] = (
    "DIG",
    "DSG",
    "DCG",
    "HYPER",
    "MIXED",
)
PREDICTED_CLASSES: tuple[str, ...] = BIOLOGICAL_CLASSES + ("UNC",)

# Classification details worth retaining in the per-gene table.
CLASSIFIER_FIELD_PATTERNS: tuple[str, ...] = (
    r"^response_(class|reason|subclass)_s1$",
    r"^transition_(2to1|2to3|2to4)_s1$",
    r"^transition_(supported|null)_(2to1|2to3|2to4)_s1$",
    r"^transition_support_method_(2to1|2to3|2to4)_s1$",
    r"^response_ratio_(2to1|2to3|2to4)_s1$",
    r"^ppd_(2to1|2to3|2to4)_s1$",
    r"^rope_probability_(2to1|2to3|2to4)_s1$",
    r"^direction_probability_(2to1|2to3|2to4)_s1$",
    r"^reverse_supported_(2to1|2to3|2to4)_s1$",
    r"^hyper_supported_(2to1|2to3|2to4)_s1$",
    r"^hyper_evidence_method_(2to1|2to3|2to4)_s1$",
    r"^fracCN_(2to1|2to3|2to4)_median_s1$",
    r"^cancel_index_(2to1|2to3|2to4)_s1$",
    r"^b_scaling_median_s1$",
    r"^b_deviation_median_s1$",
    r"^small_deviation_s1$",
    r"^dc_(gain|loss|type)_s1$",
)

POSTERIOR_FIELD_PATTERNS: tuple[str, ...] = (
    r"^lp_(2to1|2to3|2to4)_s1_(median|q025|q975)$",
    r"^fracCN_(2to1|2to3|2to4)_s1_(median|q025|q975)$",
    r"^b_scaling_s1_(median|q025|q975)$",
    r"^b_deviation_s1_(median|q025|q975)$",
    r"^ppd_fracCN_(2to1|2to3|2to4)_s1$",
    r"^p_rope_fracCN_(2to1|2to3|2to4)_s1$",
    r"^p_fracCN_(2to1|2to3|2to4)_(pos|neg)_s1$",
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Fit BDGDM to simulated datasets and evaluate recovery of "
            "DIG/DSG/DCG/HYPER/MIXED gene-dosage response classes."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--benchmark-root",
        required=True,
        help=(
            "Root produced by generate_bdgdm_deconveil_datasets.py; "
            "must contain dataset_manifest.csv."
        ),
    )
    parser.add_argument(
        "--stan-file",
        required=True,
        help="Path to the current bdgdm_single.stan model.",
    )
    parser.add_argument(
        "--output-dir",
        default="bdgdm_class_recovery",
    )

    # Dataset selection.
    parser.add_argument(
        "--scenario-filter",
        default=None,
        help="Optional regular expression applied to scenario_id.",
    )
    parser.add_argument(
        "--replicates",
        default=None,
        help="Optional comma-separated replicate indices, e.g. 0,1,2.",
    )
    parser.add_argument(
        "--classes",
        default=None,
        help=(
            "Optional comma-separated BDGDM truth classes to analyze, "
            "e.g. DSG,DCG,DIG,HYPER,MIXED."
        ),
    )
    parser.add_argument(
        "--max-genes",
        type=int,
        default=None,
        help="Development-only per-replicate limit.",
    )

    # NUTS settings: manuscript defaults.
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument(
        "--gene-workers",
        type=int,
        default=8,
        help=(
            "Number of independent genes fitted concurrently. "
            "For example, --gene-workers 8 launches up to eight gene fits at once."
        ),
    )
    parser.add_argument(
        "--parallel-chains",
        type=int,
        default=None,
        help=(
            "Number of chains run concurrently within each gene. "
            "When omitted, uses 1 if gene-workers > 1, otherwise all chains."
        ),
    )
    parser.add_argument("--iter-warmup", type=int, default=1000)
    parser.add_argument("--iter-sampling", type=int, default=1000)
    parser.add_argument("--adapt-delta", type=float, default=0.90)
    parser.add_argument("--max-treedepth", type=int, default=12)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--show-progress", action="store_true")

    # BDGDM input/QC settings.
    parser.add_argument("--et", type=float, default=0.15)
    parser.add_argument("--min-aneup", type=int, default=5)
    parser.add_argument("--min-unique-counts", type=int, default=5)
    parser.add_argument("--min-cn-abs-sum", type=float, default=1.0)

    # Manuscript diagnostic gate.
    parser.add_argument("--rhat-max", type=float, default=1.05)
    parser.add_argument("--ess-bulk-min", type=float, default=400.0)
    parser.add_argument("--ess-tail-min", type=float, default=400.0)

    # Execution/restart.
    parser.add_argument(
        "--checkpoint-every",
        type=int,
        default=10,
        help="Checkpoint each scenario/replicate every N newly attempted genes.",
    )
    parser.add_argument(
        "--resume",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument(
        "--make-plots",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        default="INFO",
    )
    return parser.parse_args(argv)


def comma_set(text: str | None, cast=str) -> set[Any] | None:
    if text is None:
        return None
    values = {cast(item.strip()) for item in str(text).split(",") if item.strip()}
    return values or None


def safe_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))


def canonical_class(value: Any) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "UNC"
    text = str(value).strip().upper()
    aliases = {
        "MIX": "MIXED",
        "MIXED": "MIXED",
        "HYPER-RESPONSIVE": "HYPER",
        "HYPERACTIVE": "HYPER",
        "HYPER": "HYPER",
        "DOSAGE-SENSITIVE": "DSG",
        "DOSAGE_SENSITIVE": "DSG",
        "DOSAGE-COMPENSATED": "DCG",
        "DOSAGE_COMPENSATED": "DCG",
        "DOSAGE-INSENSITIVE": "DIG",
        "DOSAGE_INSENSITIVE": "DIG",
        "NO_DOSAGE": "DIG",
        "UNCERTAIN": "UNC",
        "UNKNOWN": "UNC",
        "UNCLASSIFIED": "UNC",
    }
    return aliases.get(text, text)


def scalar_csv_value(value: Any) -> Any:
    """Return a value that pandas can safely write to a flat CSV."""
    if isinstance(value, (str, bool, int, float, np.integer, np.floating)):
        return value
    if value is None:
        return None
    if isinstance(value, np.ndarray) and value.ndim == 0:
        return value.item()
    return json.dumps(value, default=str)


def matches_any(key: str, patterns: Iterable[str]) -> bool:
    return any(re.fullmatch(pattern, str(key)) for pattern in patterns)


def selected_fields(
    mapping: Mapping[str, Any] | None,
    patterns: Iterable[str],
) -> dict[str, Any]:
    if not isinstance(mapping, Mapping):
        return {}
    return {
        str(key): scalar_csv_value(value)
        for key, value in mapping.items()
        if matches_any(str(key), patterns)
    }


def prepare_truth(frame: pd.DataFrame) -> pd.DataFrame:
    truth = frame.copy()
    if "gene" in truth.columns:
        truth = truth.set_index("gene", drop=True)
    truth.index = truth.index.astype(str)

    if "truth_class_bdgdm" not in truth.columns:
        if "truth_class_latent" not in truth.columns:
            raise KeyError(
                "truth.csv must contain truth_class_bdgdm or truth_class_latent."
            )
        truth["truth_class_bdgdm"] = truth["truth_class_latent"].map(
            lambda x: "DIG" if str(x).upper() == "NEUTRAL" else canonical_class(x)
        )

    truth["truth_class_bdgdm"] = truth["truth_class_bdgdm"].map(canonical_class)
    return truth


def diagnostic_gate(
    diagnostics: Mapping[str, Any] | None,
    args: argparse.Namespace,
) -> tuple[bool, dict[str, Any]]:
    d = dict(diagnostics or {})

    def number(name: str) -> float:
        try:
            return float(d.get(name, np.nan))
        except (TypeError, ValueError):
            return float("nan")

    max_rhat = number("max_rhat")
    min_bulk = number("min_bulk_ess")
    min_tail = number("min_tail_ess")
    n_div = number("n_divergent")

    complete = all(np.isfinite(x) for x in (max_rhat, min_bulk, min_tail, n_div))
    passed = bool(
        complete
        and max_rhat <= args.rhat_max
        and min_bulk >= args.ess_bulk_min
        and min_tail >= args.ess_tail_min
        and n_div == 0
    )

    return passed, {
        "diagnostic_pass": passed,
        "max_rhat": max_rhat,
        "min_bulk_ess": min_bulk,
        "min_tail_ess": min_tail,
        "n_divergent": n_div,
        "diagnostic_status": d.get("diagnostic_status"),
        "package_converged": d.get("converged"),
        "max_treedepth_observed": d.get("max_treedepth_observed"),
        "n_max_treedepth": d.get("n_max_treedepth"),
        "fraction_max_treedepth": d.get("fraction_max_treedepth"),
    }


def confusion_matrix(
    y_true: Iterable[str],
    y_pred: Iterable[str],
    labels: tuple[str, ...] = PREDICTED_CLASSES,
) -> np.ndarray:
    label_to_index = {label: i for i, label in enumerate(labels)}
    matrix = np.zeros((len(labels), len(labels)), dtype=int)

    for truth, pred in zip(y_true, y_pred):
        truth = canonical_class(truth)
        pred = canonical_class(pred)
        if truth not in label_to_index:
            continue
        if pred not in label_to_index:
            pred = "UNC"
        matrix[label_to_index[truth], label_to_index[pred]] += 1

    return matrix


def multiclass_mcc(matrix: np.ndarray) -> float:
    """Gorodkin/Jurman multiclass MCC from a square confusion matrix."""
    c = float(np.trace(matrix))
    s = float(matrix.sum())
    if s == 0:
        return float("nan")
    t = matrix.sum(axis=1).astype(float)
    p = matrix.sum(axis=0).astype(float)
    numerator = c * s - float(np.dot(t, p))
    denominator = math.sqrt(
        max(s * s - float(np.dot(p, p)), 0.0)
        * max(s * s - float(np.dot(t, t)), 0.0)
    )
    return numerator / denominator if denominator > 0 else float("nan")


def evaluate_classification(
    frame: pd.DataFrame,
) -> tuple[dict[str, float], pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Evaluate one scenario/replicate/scope."""
    data = frame.copy()
    data = data.loc[data["truth_class"].isin(BIOLOGICAL_CLASSES)].copy()
    data["predicted_class"] = data["predicted_class"].map(canonical_class)

    if data.empty:
        return {}, pd.DataFrame(), pd.DataFrame(), pd.DataFrame()

    truth = data["truth_class"].to_numpy(dtype=object)
    pred = data["predicted_class"].to_numpy(dtype=object)

    covered = pred != "UNC"
    correct = pred == truth
    n = len(data)

    # Six-class square matrix; the UNC truth row should be all zero.
    cm = confusion_matrix(truth, pred)
    mcc = multiclass_mcc(cm)

    per_class: list[dict[str, Any]] = []
    recalls: list[float] = []
    f1s: list[float] = []

    for cls in BIOLOGICAL_CLASSES:
        support = int(np.sum(truth == cls))
        if support == 0:
            continue

        tp = int(np.sum((truth == cls) & (pred == cls)))
        fp = int(np.sum((truth != cls) & (pred == cls)))
        fn = int(np.sum((truth == cls) & (pred != cls)))

        precision = tp / (tp + fp) if (tp + fp) else 0.0
        recall = tp / (tp + fn) if (tp + fn) else 0.0
        f1 = (
            2.0 * precision * recall / (precision + recall)
            if (precision + recall)
            else 0.0
        )
        recalls.append(recall)
        f1s.append(f1)
        per_class.append(
            {
                "class": cls,
                "support": support,
                "predicted_count": int(np.sum(pred == cls)),
                "precision": precision,
                "recall": recall,
                "f1": f1,
            }
        )

    metrics = {
        "n_evaluable": float(n),
        "accuracy_including_unc": float(np.mean(correct)),
        "classification_coverage": float(np.mean(covered)),
        "selective_accuracy": (
            float(np.mean(correct[covered])) if np.any(covered) else float("nan")
        ),
        "incorrect_confident_call_rate": float(np.mean(covered & ~correct)),
        "unc_rate": float(np.mean(~covered)),
        "balanced_accuracy": float(np.mean(recalls)) if recalls else float("nan"),
        "macro_f1": float(np.mean(f1s)) if f1s else float("nan"),
        "multiclass_mcc": float(mcc),
    }

    confusion_rows: list[dict[str, Any]] = []
    normalized_rows: list[dict[str, Any]] = []
    for i, truth_class in enumerate(BIOLOGICAL_CLASSES):
        row_total = int(cm[i, :].sum())
        for j, pred_class in enumerate(PREDICTED_CLASSES):
            count = int(cm[i, j])
            confusion_rows.append(
                {
                    "truth_class": truth_class,
                    "predicted_class": pred_class,
                    "count": count,
                }
            )
            normalized_rows.append(
                {
                    "truth_class": truth_class,
                    "predicted_class": pred_class,
                    "fraction": count / row_total if row_total else np.nan,
                }
            )

    frequency_rows: list[dict[str, Any]] = []
    for cls in BIOLOGICAL_CLASSES:
        frequency_rows.append(
            {
                "class": cls,
                "truth_n": int(np.sum(truth == cls)),
                "predicted_n": int(np.sum(pred == cls)),
            }
        )
    frequency_rows.append(
        {
            "class": "UNC",
            "truth_n": 0,
            "predicted_n": int(np.sum(pred == "UNC")),
        }
    )

    return (
        metrics,
        pd.DataFrame(per_class),
        pd.DataFrame(confusion_rows),
        pd.DataFrame(normalized_rows),
        pd.DataFrame(frequency_rows),
    )


def write_checkpoint(rows: list[dict[str, Any]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    pd.DataFrame(rows).to_csv(temporary, index=False)
    temporary.replace(path)



class _ParallelChainsModelProxy:
    """Inject ``parallel_chains`` into CmdStanModel.sample calls."""

    def __init__(self, model: Any, parallel_chains: int):
        self._model = model
        self._parallel_chains = int(parallel_chains)

    def sample(self, *args: Any, **kwargs: Any) -> Any:
        kwargs.setdefault("parallel_chains", self._parallel_chains)
        return self._model.sample(*args, **kwargs)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._model, name)


def _available_cpus() -> int | None:
    """Best-effort CPU count, preferring the current SLURM allocation."""
    for variable in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"):
        value = os.environ.get(variable)
        if value:
            try:
                return int(str(value).split("(")[0])
            except ValueError:
                pass
    return os.cpu_count()


def configure_parallelism(args: argparse.Namespace) -> None:
    """Resolve gene- and chain-level parallelism and warn on oversubscription."""
    if args.gene_workers < 1:
        raise ValueError("--gene-workers must be at least 1.")
    if args.chains < 1:
        raise ValueError("--chains must be at least 1.")

    if args.parallel_chains is None:
        args.parallel_chains = 1 if args.gene_workers > 1 else args.chains

    if args.parallel_chains < 1:
        raise ValueError("--parallel-chains must be at least 1.")
    if args.parallel_chains > args.chains:
        raise ValueError("--parallel-chains cannot exceed --chains.")

    requested = int(args.gene_workers * args.parallel_chains)
    available = _available_cpus()

    LOGGER.info(
        "Parallel fitting: gene_workers=%d, chains=%d, parallel_chains=%d "
        "(up to ~%d simultaneous CmdStan chain processes).",
        args.gene_workers,
        args.chains,
        args.parallel_chains,
        requested,
    )

    if available is not None and requested > available:
        LOGGER.warning(
            "Potential CPU oversubscription: gene_workers * parallel_chains = %d, "
            "but only %d CPU(s) appear available.",
            requested,
            available,
        )

    if args.show_progress and args.gene_workers > 1:
        LOGGER.warning(
            "--show-progress with concurrent genes can interleave CmdStan output."
        )



def fit_and_classify_gene(
    *,
    gene: str,
    gene_df: pd.DataFrame,
    truth_row: pd.Series,
    scenario_id: str,
    replicate: int,
    seed: int,
    model: Any,
    args: argparse.Namespace,
    fit_one_gene_bdgdm: Any,
    BDGDMConfig: Any,
    classify_fit: Any,
    thresholds: Any,
) -> dict[str, Any]:
    """Run the actual package fit + classifier for one simulated gene."""
    start = time.perf_counter()

    # The corrected simulator is single-group.  Fail early if a wrong dataset
    # is accidentally supplied to this benchmark.
    if "subtype" in gene_df.columns:
        subtype_count = gene_df["subtype"].astype(str).nunique(dropna=True)
        if subtype_count != 1:
            raise ValueError(
                f"Expected one simulated subtype for class recovery, found {subtype_count}."
            )

    config = BDGDMConfig(
        engine="nuts",
        chains=args.chains,
        iter_warmup=args.iter_warmup,
        iter_sampling=args.iter_sampling,
        adapt_delta=args.adapt_delta,
        max_treedepth=args.max_treedepth,
        seed=seed,
        show_progress=args.show_progress,
        return_all_subtypes=True,
        return_ppc=False,
        save_ppc_draws=False,
        save_draws=False,
        save_summary=False,
        output_dir=None,
    )

    fit = fit_one_gene_bdgdm(
        gene_df,
        model_single=model,
        # The input has one subtype, so this object is never selected.
        model_subtype=model,
        gene=gene,
        subtype_col="subtype",
        subtype_order=None,
        cna="all",
        et=args.et,
        min_aneup=args.min_aneup,
        min_unique_counts=args.min_unique_counts,
        min_cn_abs_sum=args.min_cn_abs_sum,
        config=config,
    )

    classified = classify_fit(fit, thresholds=thresholds)
    predicted = canonical_class(classified.get("response_class_s1", "UNC"))
    diagnostic_pass, diagnostic_values = diagnostic_gate(
        getattr(fit, "diagnostics", {}),
        args,
    )

    row: dict[str, Any] = {
        "scenario_id": scenario_id,
        "replicate": int(replicate),
        "gene": gene,
        "fit_status": "ok",
        "truth_class": canonical_class(truth_row["truth_class_bdgdm"]),
        "truth_class_latent": truth_row.get("truth_class_latent"),
        "predicted_class": predicted,
        "correct": predicted == canonical_class(truth_row["truth_class_bdgdm"]),
        "runtime_seconds": time.perf_counter() - start,
        **diagnostic_values,
    }

    # Retain useful simulation truth for error analysis, never for fitting.
    for key in (
        "true_b0_log",
        "true_b_scaling",
        "true_b_deviation",
        "true_phi",
        "true_transition_2to1",
        "true_transition_2to3",
        "true_transition_2to4",
        "true_ratio_2to1",
        "true_ratio_2to3",
        "true_ratio_2to4",
        "n_altered_tumor_cn_true",
        "n_neutral_tumor_cn_true",
        "n_unique_tumor_cn_true",
        "mean_tumor_cn_true",
        "sd_tumor_cn_true",
    ):
        if key in truth_row.index:
            row[key] = truth_row[key]

    row.update(selected_fields(classified, CLASSIFIER_FIELD_PATTERNS))
    row.update(
        selected_fields(
            getattr(fit, "posterior", {}),
            POSTERIOR_FIELD_PATTERNS,
        )
    )
    return row


def aggregate_outputs(
    predictions: pd.DataFrame,
    output_dir: Path,
) -> None:
    metric_rows: list[dict[str, Any]] = []
    per_class_rows: list[dict[str, Any]] = []
    confusion_rows: list[dict[str, Any]] = []
    normalized_rows: list[dict[str, Any]] = []
    frequency_rows: list[dict[str, Any]] = []

    for (scenario_id, replicate), group in predictions.groupby(
        ["scenario_id", "replicate"],
        sort=False,
    ):
        attempted = len(group)
        successful = group["fit_status"].eq("ok")
        diagnostic_pass = successful & group["diagnostic_pass"].fillna(False).astype(bool)

        # Operational fitting metrics are always reported.
        operational = {
            "n_attempted": float(attempted),
            "fit_success_rate": float(successful.mean()) if attempted else np.nan,
            "diagnostic_pass_rate_all_attempted": (
                float(diagnostic_pass.mean()) if attempted else np.nan
            ),
            "diagnostic_pass_rate_successful": (
                float(diagnostic_pass.sum() / successful.sum())
                if successful.sum()
                else np.nan
            ),
        }
        for metric, value in operational.items():
            metric_rows.append(
                {
                    "scenario_id": scenario_id,
                    "replicate": int(replicate),
                    "scope": "operational",
                    "metric": metric,
                    "value": value,
                }
            )

        scopes = {
            "successful_fits": group.loc[successful],
            "diagnostic_pass": group.loc[diagnostic_pass],
        }

        for scope, data in scopes.items():
            (
                metrics,
                per_class,
                confusion,
                normalized,
                frequencies,
            ) = evaluate_classification(data)

            for metric, value in metrics.items():
                metric_rows.append(
                    {
                        "scenario_id": scenario_id,
                        "replicate": int(replicate),
                        "scope": scope,
                        "metric": metric,
                        "value": value,
                    }
                )

            if not per_class.empty:
                per_class.insert(0, "scope", scope)
                per_class.insert(0, "replicate", int(replicate))
                per_class.insert(0, "scenario_id", scenario_id)
                per_class_rows.extend(per_class.to_dict("records"))

            if not confusion.empty:
                confusion.insert(0, "scope", scope)
                confusion.insert(0, "replicate", int(replicate))
                confusion.insert(0, "scenario_id", scenario_id)
                confusion_rows.extend(confusion.to_dict("records"))

            if not normalized.empty:
                normalized.insert(0, "scope", scope)
                normalized.insert(0, "replicate", int(replicate))
                normalized.insert(0, "scenario_id", scenario_id)
                normalized_rows.extend(normalized.to_dict("records"))

            if not frequencies.empty:
                frequencies.insert(0, "scope", scope)
                frequencies.insert(0, "replicate", int(replicate))
                frequencies.insert(0, "scenario_id", scenario_id)
                frequency_rows.extend(frequencies.to_dict("records"))

    metrics = pd.DataFrame(metric_rows)
    per_class = pd.DataFrame(per_class_rows)
    confusion = pd.DataFrame(confusion_rows)
    normalized = pd.DataFrame(normalized_rows)
    frequencies = pd.DataFrame(frequency_rows)

    metrics.to_csv(
        output_dir / "classification_metrics_by_replicate.csv",
        index=False,
    )
    per_class.to_csv(
        output_dir / "per_class_metrics_by_replicate.csv",
        index=False,
    )
    confusion.to_csv(
        output_dir / "confusion_counts_by_replicate.csv",
        index=False,
    )
    normalized.to_csv(
        output_dir / "confusion_row_normalized_by_replicate.csv",
        index=False,
    )
    frequencies.to_csv(
        output_dir / "class_frequencies_by_replicate.csv",
        index=False,
    )

    if not metrics.empty:
        summary = (
            metrics.groupby(["scenario_id", "scope", "metric"], dropna=False)["value"]
            .agg(["count", "mean", "std", "median"])
            .reset_index()
        )
        quantiles = (
            metrics.groupby(["scenario_id", "scope", "metric"], dropna=False)["value"]
            .quantile([0.025, 0.975])
            .unstack()
            .rename(columns={0.025: "q025", 0.975: "q975"})
            .reset_index()
        )
        summary = summary.merge(
            quantiles,
            on=["scenario_id", "scope", "metric"],
            how="left",
        )
        summary.to_csv(
            output_dir / "classification_metrics_summary.csv",
            index=False,
        )

    if not per_class.empty:
        summary_class = (
            per_class.groupby(["scenario_id", "scope", "class"], dropna=False)[
                ["precision", "recall", "f1"]
            ]
            .agg(["count", "mean", "std", "median"])
        )
        summary_class.columns = [
            "_".join(str(part) for part in column if part)
            for column in summary_class.columns
        ]
        summary_class = summary_class.reset_index()
        summary_class.to_csv(
            output_dir / "per_class_metrics_summary.csv",
            index=False,
        )


def make_plots(predictions: pd.DataFrame, output_dir: Path) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        LOGGER.warning("matplotlib is unavailable; skipping plots.")
        return

    figure_dir = output_dir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)

    data = predictions.loc[
        predictions["fit_status"].eq("ok")
        & predictions["diagnostic_pass"].fillna(False).astype(bool)
        & predictions["truth_class"].isin(BIOLOGICAL_CLASSES)
    ].copy()

    if data.empty:
        LOGGER.warning("No diagnostic-pass classifications available for plotting.")
        return

    cm = confusion_matrix(
        data["truth_class"],
        data["predicted_class"],
    )
    cm = cm[: len(BIOLOGICAL_CLASSES), :]
    row_sums = cm.sum(axis=1, keepdims=True)
    normalized = np.divide(
        cm,
        row_sums,
        out=np.zeros_like(cm, dtype=float),
        where=row_sums > 0,
    )

    fig, ax = plt.subplots(figsize=(7.2, 5.3))
    image = ax.imshow(normalized, vmin=0.0, vmax=1.0, aspect="auto")
    ax.set_xticks(np.arange(len(PREDICTED_CLASSES)))
    ax.set_xticklabels(PREDICTED_CLASSES)
    ax.set_yticks(np.arange(len(BIOLOGICAL_CLASSES)))
    ax.set_yticklabels(BIOLOGICAL_CLASSES)
    ax.set_xlabel("Predicted BDGDM class")
    ax.set_ylabel("True simulated class")
    ax.set_title("BDGDM dosage-response class recovery")
    for i in range(normalized.shape[0]):
        for j in range(normalized.shape[1]):
            ax.text(
                j,
                i,
                f"{normalized[i, j]:.2f}\n(n={cm[i, j]})",
                ha="center",
                va="center",
                fontsize=8,
            )
    fig.colorbar(image, ax=ax, label="Row-normalized fraction")
    fig.tight_layout()
    fig.savefig(
        figure_dir / "confusion_matrix_diagnostic_pass.pdf",
        bbox_inches="tight",
    )
    fig.savefig(
        figure_dir / "confusion_matrix_diagnostic_pass.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # Per-class F1: replicate-level mean +/- SD, preserving replicate as the
    # statistical unit rather than pooling genes for the metric.
    records: list[dict[str, Any]] = []
    for (scenario, replicate), group in data.groupby(
        ["scenario_id", "replicate"],
        sort=False,
    ):
        _, per_class, _, _, _ = evaluate_classification(group)
        if not per_class.empty:
            per_class["scenario_id"] = scenario
            per_class["replicate"] = replicate
            records.extend(per_class.to_dict("records"))

    per_class_frame = pd.DataFrame(records)
    if not per_class_frame.empty:
        summary = (
            per_class_frame.groupby("class")["f1"]
            .agg(["mean", "std"])
            .reindex(BIOLOGICAL_CLASSES)
            .dropna(how="all")
        )
        x = np.arange(len(summary))
        fig, ax = plt.subplots(figsize=(6.8, 4.6))
        ax.errorbar(
            x,
            summary["mean"].to_numpy(),
            yerr=summary["std"].fillna(0.0).to_numpy(),
            fmt="o",
            capsize=4,
        )
        ax.set_xticks(x)
        ax.set_xticklabels(summary.index)
        ax.set_ylim(0.0, 1.05)
        ax.set_ylabel("F1 score")
        ax.set_xlabel("True dosage-response class")
        ax.set_title("Per-class recovery across simulation replicates")
        fig.tight_layout()
        fig.savefig(
            figure_dir / "per_class_f1_diagnostic_pass.pdf",
            bbox_inches="tight",
        )
        fig.savefig(
            figure_dir / "per_class_f1_diagnostic_pass.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)




def run(args: argparse.Namespace) -> int:
    # Fail early if CmdStan is not configured in the active environment.
    cmdstan_path()

    LOGGER.info(
        "Using BDGDM package: %s",
        getattr(bdgdm, "__file__", "unknown"),
    )
    LOGGER.info(
        "Using classifier: bdgdm.classify.ClassificationThresholds / classify_fit"
    )

    benchmark_root = Path(args.benchmark_root).expanduser().resolve()
    manifest_path = benchmark_root / "dataset_manifest.csv"
    if not manifest_path.exists():
        raise FileNotFoundError(f"Manifest not found: {manifest_path}")

    stan_file = Path(args.stan_file).expanduser().resolve()
    if not stan_file.exists():
        raise FileNotFoundError(f"Stan model not found: {stan_file}")

    output_dir = Path(args.output_dir).expanduser().resolve()
    checkpoint_dir = output_dir / "checkpoints"
    output_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_dir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(manifest_path)
    required = {
        "scenario_id",
        "replicate",
        "truth_path",
        "bdgdm_tumor_long_path",
    }
    missing = required - set(manifest.columns)
    if missing:
        raise KeyError(
            "dataset_manifest.csv is missing: " + ", ".join(sorted(missing))
        )

    if args.scenario_filter:
        manifest = manifest.loc[
            manifest["scenario_id"].astype(str).str.contains(
                args.scenario_filter,
                regex=True,
                na=False,
            )
        ].copy()

    replicate_filter = comma_set(args.replicates, int)
    if replicate_filter is not None:
        manifest = manifest.loc[
            manifest["replicate"].astype(int).isin(replicate_filter)
        ].copy()

    if manifest.empty:
        raise ValueError("No scenario/replicate rows remain after filtering.")

    class_filter = comma_set(args.classes, str)
    if class_filter is not None:
        class_filter = {canonical_class(x) for x in class_filter}

    configure_parallelism(args)

    LOGGER.info("Compiling Stan model: %s", stan_file)
    compiled_model = CmdStanModel(stan_file=str(stan_file))
    model = _ParallelChainsModelProxy(
        compiled_model,
        parallel_chains=args.parallel_chains,
    )

    # Keep package defaults unless the package itself changes them.
    thresholds = ClassificationThresholds()

    config_record: dict[str, Any] = {
        "arguments": vars(args),
        "biological_classes": list(BIOLOGICAL_CLASSES),
        "classification_thresholds": (
            asdict(thresholds)
            if is_dataclass(thresholds)
            else str(thresholds)
        ),
    }
    (output_dir / "classification_config.json").write_text(
        json.dumps(config_record, indent=2, default=str),
        encoding="utf-8",
    )

    for manifest_number, manifest_row in manifest.reset_index(drop=True).iterrows():
        scenario_id = str(manifest_row["scenario_id"])
        replicate = int(manifest_row["replicate"])

        LOGGER.info(
            "Scenario %s, replicate %d (%d/%d)",
            scenario_id,
            replicate,
            manifest_number + 1,
            len(manifest),
        )

        truth_path = benchmark_root / str(manifest_row["truth_path"])
        data_path = benchmark_root / str(manifest_row["bdgdm_tumor_long_path"])
        if not truth_path.exists():
            raise FileNotFoundError(truth_path)
        if not data_path.exists():
            raise FileNotFoundError(data_path)

        truth = prepare_truth(pd.read_csv(truth_path, index_col=0))
        tumor_long = pd.read_csv(data_path)
        if "gene" not in tumor_long.columns:
            raise KeyError(f"BDGDM table lacks `gene`: {data_path}")

        tumor_long["gene"] = tumor_long["gene"].astype(str)
        grouped = {
            str(gene): group.copy()
            for gene, group in tumor_long.groupby("gene", sort=False)
        }

        genes = [gene for gene in truth.index if gene in grouped]
        if class_filter is not None:
            genes = [
                gene
                for gene in genes
                if canonical_class(truth.loc[gene, "truth_class_bdgdm"])
                in class_filter
            ]
        if args.max_genes is not None:
            genes = genes[: args.max_genes]

        checkpoint = checkpoint_dir / (
            f"{safe_filename(scenario_id)}__replicate_{replicate:03d}.csv"
        )
        rows: list[dict[str, Any]] = []
        completed: set[str] = set()

        if args.resume and checkpoint.exists():
            old = pd.read_csv(checkpoint)
            rows = old.to_dict("records")
            if "gene" in old.columns:
                completed = set(old["gene"].astype(str))
            LOGGER.info("Resuming with %d attempted genes.", len(completed))

        pending = [
            (gene_index, gene)
            for gene_index, gene in enumerate(genes)
            if gene not in completed
        ]

        LOGGER.info(
            "Replicate %d: %d total genes, %d already attempted, %d pending; "
            "running up to %d genes concurrently.",
            replicate,
            len(genes),
            len(completed),
            len(pending),
            args.gene_workers,
        )

        returned = 0

        # CmdStan does the heavy work in external processes. A thread pool
        # therefore launches independent gene fits without pickling the
        # compiled CmdStanModel or BDGDMFit objects.
        with ThreadPoolExecutor(
            max_workers=args.gene_workers,
            thread_name_prefix="bdgdm-class-gene",
        ) as executor:
            future_to_context: dict[Any, tuple[int, str, pd.Series]] = {}

            for gene_index, gene in pending:
                truth_row = truth.loc[gene]
                fit_seed = (
                    int(args.seed)
                    + manifest_number * 1_000_000
                    + replicate * 10_000
                    + gene_index
                )

                future = executor.submit(
                    fit_and_classify_gene,
                    gene=gene,
                    gene_df=grouped[gene],
                    truth_row=truth_row,
                    scenario_id=scenario_id,
                    replicate=replicate,
                    seed=fit_seed,
                    model=model,
                    args=args,
                    fit_one_gene_bdgdm=fit_one_gene_bdgdm,
                    BDGDMConfig=BDGDMConfig,
                    classify_fit=classify_fit,
                    thresholds=thresholds,
                )
                future_to_context[future] = (gene_index, gene, truth_row)

            for future in as_completed(future_to_context):
                gene_index, gene, truth_row = future_to_context[future]
                returned += 1

                try:
                    row = future.result()
                    LOGGER.info(
                        "%s | truth=%s | predicted=%s | diag=%s "
                        "(%d/%d returned)",
                        gene,
                        row["truth_class"],
                        row["predicted_class"],
                        row["diagnostic_pass"],
                        returned,
                        len(pending),
                    )
                except Exception as exc:
                    LOGGER.error(
                        "Fit/classification failed for %s / replicate %d / %s: "
                        "%s: %s",
                        scenario_id,
                        replicate,
                        gene,
                        type(exc).__name__,
                        exc,
                    )
                    row = {
                        "scenario_id": scenario_id,
                        "replicate": replicate,
                        "gene": gene,
                        "fit_status": "failed",
                        "truth_class": canonical_class(
                            truth_row["truth_class_bdgdm"]
                        ),
                        "truth_class_latent": truth_row.get("truth_class_latent"),
                        "predicted_class": "FIT_FAILED",
                        "correct": False,
                        "diagnostic_pass": False,
                        "error_type": type(exc).__name__,
                        "error": str(exc),
                    }

                # Shared result/checkpoint state is modified only by the main thread.
                rows.append(row)

                if (
                    args.checkpoint_every > 0
                    and returned % args.checkpoint_every == 0
                ):
                    write_checkpoint(rows, checkpoint)

        write_checkpoint(rows, checkpoint)

    checkpoint_files = sorted(checkpoint_dir.glob("*__replicate_*.csv"))
    if not checkpoint_files:
        raise RuntimeError("No classification checkpoints were produced.")

    predictions = pd.concat(
        [pd.read_csv(path) for path in checkpoint_files],
        ignore_index=True,
    )
    predictions["truth_class"] = predictions["truth_class"].map(canonical_class)
    predictions["predicted_class"] = predictions["predicted_class"].map(
        lambda x: "FIT_FAILED" if str(x) == "FIT_FAILED" else canonical_class(x)
    )

    predictions.to_csv(
        output_dir / "gene_class_predictions.csv",
        index=False,
    )

    failed = predictions.loc[predictions["fit_status"].ne("ok")].copy()
    failed.to_csv(output_dir / "failed_fits.csv", index=False)

    aggregate_outputs(predictions, output_dir)

    if args.make_plots:
        make_plots(predictions, output_dir)

    n_attempted = len(predictions)
    n_successful = int(predictions["fit_status"].eq("ok").sum())
    n_diag = int(
        (
            predictions["fit_status"].eq("ok")
            & predictions["diagnostic_pass"].fillna(False).astype(bool)
        ).sum()
    )
    LOGGER.info(
        "Classification benchmark complete: attempted=%d, successful=%d, "
        "diagnostic-pass=%d.",
        n_attempted,
        n_successful,
        n_diag,
    )
    LOGGER.info("Results written to %s", output_dir)
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s | %(levelname)s | %(message)s",
    )
    try:
        return run(args)
    except Exception:
        LOGGER.exception("BDGDM class-recovery benchmark failed.")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
