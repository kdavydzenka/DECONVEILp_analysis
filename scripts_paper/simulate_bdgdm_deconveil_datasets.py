#!/usr/bin/env python3
"""Generate method-specific simulation datasets for DeConveil and BDGDM.

This script intentionally does only three things:

1. build simulation scenarios;
2. generate shared simulated data and truth;
3. write separate, truth-free input datasets for DeConveil and BDGDM.

It does not execute either method and it does not calculate benchmark metrics.
Those steps can be run later using the generated ``dataset_manifest.csv``.

Requirements
------------
Keep this file in the same directory as ``benchmark_bdgdm_deconveil.py``.
The latter supplies the validated simulation model through:

- ``apply_preset``;
- ``build_scenarios``;
- ``simulate_dataset``.

Output layout
-------------

output_dir/
├── generator_config.json
├── dataset_manifest.csv
├── input_schema.json
└── <scenario_id>/
    └── replicate_000/
        ├── shared/
        │   ├── truth.csv
        │   └── simulation_metadata.json
        ├── deconveil/
        │   ├── counts.csv.gz
        │   ├── copy_number_observed.csv.gz
        │   ├── metadata.csv
        │   ├── size_factors.csv
        │   └── purity.csv
        ├── bdgdm/
        │   └── tumor_long.csv.gz
        └── _COMPLETE

The method-specific files never contain ``truth_*`` or ``true_*`` columns.

Scientific benchmark modes
--------------------------
``--classes shared`` (default) is intended for the principal BDGDM--DeConveil
head-to-head benchmark. ``--classes extended`` adds HYPER and MIXED for the
BDGDM-specific fine-class benchmark.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import shutil
from dataclasses import asdict
from pathlib import Path
from typing import Any, Sequence

import pandas as pd

try:
    from benchmark_bdgdm_deconveil import (
        SimulatedDataset,
        apply_preset,
        build_scenarios,
        simulate_dataset,
    )
except ImportError as exc:
    raise ImportError(
        "Could not import benchmark_bdgdm_deconveil.py. "
        "Place generate_bdgdm_deconveil_datasets.py in the same directory "
        "as benchmark_bdgdm_deconveil.py, or add that directory to PYTHONPATH."
    ) from exc


LOGGER = logging.getLogger("bdgdm_deconveil_generator")

TRUTH_PREFIXES = ("truth_", "true_")


# -----------------------------------------------------------------------------
# Small utility functions
# -----------------------------------------------------------------------------


def atomic_json_dump(value: Any, path: Path) -> None:
    """Write JSON through a temporary file followed by an atomic rename."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")

    try:
        with temporary.open("w", encoding="utf-8") as handle:
            json.dump(value, handle, indent=2, default=float)
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def atomic_csv_dump(
    frame: pd.DataFrame,
    path: Path,
    *,
    index: bool,
) -> None:
    """Write CSV or CSV.GZ through a temporary file and atomic rename."""
    path.parent.mkdir(parents=True, exist_ok=True)

    # Preserve the final suffix so pandas infers gzip compression correctly.
    suffix = "".join(path.suffixes)
    temporary = path.with_name(
        f".{path.stem}.{os.getpid()}.tmp{suffix}"
    )

    try:
        compression = "gzip" if path.name.endswith(".gz") else None
        frame.to_csv(
            temporary,
            index=index,
            compression=compression,
        )
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def relative_path(path: Path, root: Path) -> str:
    """Return a stable POSIX path relative to the benchmark root."""
    return path.relative_to(root).as_posix()


def truth_columns(frame: pd.DataFrame) -> list[str]:
    """Identify columns that expose simulated ground truth."""
    return [
        column
        for column in frame.columns
        if str(column).startswith(TRUTH_PREFIXES)
    ]


# -----------------------------------------------------------------------------
# Method-specific datasets
# -----------------------------------------------------------------------------


def make_deconveil_inputs(
    dataset: SimulatedDataset,
) -> dict[str, pd.DataFrame | pd.Series]:
    """Create the truth-free matrices used by DeConveil.

    Orientation is samples by genes for both counts and copy number, matching
    the simulator's original DeConveil interface.
    """
    inputs: dict[str, pd.DataFrame | pd.Series] = {
        "counts": dataset.counts.copy(),
        "copy_number_observed": dataset.copy_number_observed.copy(),
        "metadata": dataset.metadata.copy(),
        "size_factors": dataset.size_factors.copy(),
        "purity": dataset.purity.copy(),
    }

    counts = inputs["counts"]
    copy_number = inputs["copy_number_observed"]
    metadata = inputs["metadata"]

    assert isinstance(counts, pd.DataFrame)
    assert isinstance(copy_number, pd.DataFrame)
    assert isinstance(metadata, pd.DataFrame)

    if not counts.index.equals(copy_number.index):
        raise ValueError("DeConveil count and CN sample indices are misaligned.")

    if not counts.columns.equals(copy_number.columns):
        raise ValueError("DeConveil count and CN gene columns are misaligned.")

    if not counts.index.equals(metadata.index):
        raise ValueError("DeConveil metadata is not aligned with count samples.")

    if "condition" not in metadata.columns:
        raise KeyError("DeConveil metadata must contain 'condition'.")

    return inputs


def make_bdgdm_input(
    dataset: SimulatedDataset,
) -> pd.DataFrame:
    """Create a tumour-only, truth-free long table for BDGDM.

    Compatibility aliases are retained so that adapters can use either:

    - ``sample`` or ``sampleID``;
    - ``count``, ``expression``, or ``expr``;
    - ``size_factor`` or ``sf``.
    """
    frame = dataset.bdgdm_long.copy()

    # The original simulation table contains truth for convenient internal
    # evaluation. Remove it before exposing data to a fitted method.
    leakage_columns = truth_columns(frame)
    if leakage_columns:
        frame = frame.drop(columns=leakage_columns)

    if "sample" not in frame.columns:
        raise KeyError("BDGDM input must contain 'sample'.")

    if "gene" not in frame.columns:
        raise KeyError("BDGDM input must contain 'gene'.")

    if "count" not in frame.columns:
        raise KeyError("BDGDM input must contain 'count'.")

    if "copies" not in frame.columns:
        raise KeyError("BDGDM input must contain 'copies'.")

    if "sampleID" not in frame.columns:
        frame["sampleID"] = frame["sample"]

    if "expression" not in frame.columns:
        frame["expression"] = frame["count"]

    if "expr" not in frame.columns:
        frame["expr"] = frame["count"]

    if "size_factor" in frame.columns and "sf" not in frame.columns:
        frame["sf"] = frame["size_factor"]

    if "sf" in frame.columns and "size_factor" not in frame.columns:
        frame["size_factor"] = frame["sf"]

    if "condition" in frame.columns:
        invalid_condition = ~frame["condition"].astype(str).eq("tumor")
        if invalid_condition.any():
            raise ValueError("BDGDM input must contain tumour samples only.")

    remaining_truth = truth_columns(frame)
    if remaining_truth:
        raise RuntimeError(
            "Truth leakage remains in BDGDM input: "
            + ", ".join(remaining_truth)
        )

    preferred_order = [
        "sample",
        "sampleID",
        "gene",
        "count",
        "expression",
        "expr",
        "copies",
        "size_factor",
        "sf",
        "purity",
        "subtype",
        "condition",
    ]
    ordered_columns = [
        column for column in preferred_order if column in frame.columns
    ]
    remaining_columns = [
        column for column in frame.columns if column not in ordered_columns
    ]

    return frame[ordered_columns + remaining_columns].reset_index(drop=True)


# -----------------------------------------------------------------------------
# Writing one replicate
# -----------------------------------------------------------------------------


def write_replicate(
    *,
    dataset: SimulatedDataset,
    output_root: Path,
    replicate_directory: Path,
    save_latent_matrices: bool,
    overwrite: bool,
) -> dict[str, Any]:
    """Write one scenario/replicate using a completion marker."""
    complete_marker = replicate_directory / "_COMPLETE"

    if complete_marker.exists() and not overwrite:
        LOGGER.info("Complete replicate exists; skipping: %s", replicate_directory)
        return manifest_row(
            dataset=dataset,
            output_root=output_root,
            replicate_directory=replicate_directory,
            status="existing",
        )

    if replicate_directory.exists():
        if overwrite:
            shutil.rmtree(replicate_directory)
        else:
            raise FileExistsError(
                f"Incomplete output directory already exists: {replicate_directory}. "
                "Use --overwrite to regenerate it."
            )

    temporary_directory = replicate_directory.with_name(
        f".{replicate_directory.name}.{os.getpid()}.tmp"
    )

    if temporary_directory.exists():
        shutil.rmtree(temporary_directory)

    shared_directory = temporary_directory / "shared"
    deconveil_directory = temporary_directory / "deconveil"
    bdgdm_directory = temporary_directory / "bdgdm"

    try:
        shared_directory.mkdir(parents=True, exist_ok=True)
        deconveil_directory.mkdir(parents=True, exist_ok=True)
        bdgdm_directory.mkdir(parents=True, exist_ok=True)

        # Shared truth is stored separately from both method inputs.
        atomic_csv_dump(
            dataset.truth,
            shared_directory / "truth.csv",
            index=True,
        )

        simulation_metadata = {
            "scenario": asdict(dataset.scenario),
            "replicate": dataset.replicate,
            "seed": dataset.seed,
            "orientation": {
                "deconveil_counts": "samples_by_genes",
                "deconveil_copy_number": "samples_by_genes",
                "bdgdm_tumor_long": "one_row_per_tumor_sample_gene",
            },
        }
        atomic_json_dump(
            simulation_metadata,
            shared_directory / "simulation_metadata.json",
        )

        if save_latent_matrices:
            atomic_csv_dump(
                dataset.copy_number_true,
                shared_directory / "copy_number_true.csv.gz",
                index=True,
            )
            atomic_csv_dump(
                dataset.expected_counts,
                shared_directory / "expected_counts.csv.gz",
                index=True,
            )

        deconveil_inputs = make_deconveil_inputs(dataset)
        atomic_csv_dump(
            deconveil_inputs["counts"],
            deconveil_directory / "counts.csv.gz",
            index=True,
        )
        atomic_csv_dump(
            deconveil_inputs["copy_number_observed"],
            deconveil_directory / "copy_number_observed.csv.gz",
            index=True,
        )
        atomic_csv_dump(
            deconveil_inputs["metadata"],
            deconveil_directory / "metadata.csv",
            index=True,
        )

        size_factors = deconveil_inputs["size_factors"]
        purity = deconveil_inputs["purity"]
        assert isinstance(size_factors, pd.Series)
        assert isinstance(purity, pd.Series)
        atomic_csv_dump(
            size_factors.rename("size_factor").to_frame(),
            deconveil_directory / "size_factors.csv",
            index=True,
        )
        atomic_csv_dump(
            purity.rename("purity").to_frame(),
            deconveil_directory / "purity.csv",
            index=True,
        )

        bdgdm_input = make_bdgdm_input(dataset)
        atomic_csv_dump(
            bdgdm_input,
            bdgdm_directory / "tumor_long.csv.gz",
            index=False,
        )

        # Record method-input schemas beside the data for reproducibility.
        atomic_json_dump(
            {
                "counts_shape": list(deconveil_inputs["counts"].shape),
                "copy_number_shape": list(
                    deconveil_inputs["copy_number_observed"].shape
                ),
                "metadata_columns": list(
                    deconveil_inputs["metadata"].columns
                ),
            },
            deconveil_directory / "input_info.json",
        )
        atomic_json_dump(
            {
                "shape": list(bdgdm_input.shape),
                "columns": list(bdgdm_input.columns),
                "truth_columns_removed": True,
            },
            bdgdm_directory / "input_info.json",
        )

        (temporary_directory / "_COMPLETE").write_text(
            "complete\n",
            encoding="utf-8",
        )

        replicate_directory.parent.mkdir(parents=True, exist_ok=True)
        os.replace(temporary_directory, replicate_directory)

    except Exception:
        if temporary_directory.exists():
            shutil.rmtree(temporary_directory)
        raise

    return manifest_row(
        dataset=dataset,
        output_root=output_root,
        replicate_directory=replicate_directory,
        status="generated",
    )


def manifest_row(
    *,
    dataset: SimulatedDataset,
    output_root: Path,
    replicate_directory: Path,
    status: str,
) -> dict[str, Any]:
    """Build one row for dataset_manifest.csv."""
    shared = replicate_directory / "shared"
    deconveil = replicate_directory / "deconveil"
    bdgdm = replicate_directory / "bdgdm"
    scenario = dataset.scenario

    return {
        "status": status,
        "scenario_id": scenario.scenario_id,
        "replicate": dataset.replicate,
        "seed": dataset.seed,
        "n_genes": scenario.n_genes,
        "n_normal": scenario.n_normal,
        "n_tumor": scenario.n_tumor,
        "cn_signal": scenario.cn_signal,
        "cn_noise_rate": scenario.cn_noise_rate,
        "purity_low": scenario.purity_low,
        "purity_high": scenario.purity_high,
        "dispersion_scale": scenario.dispersion_scale,
        "min_altered_support": scenario.min_altered_support,
        "min_neutral_support": scenario.min_neutral_support,
        "truth_path": relative_path(shared / "truth.csv", output_root),
        "simulation_metadata_path": relative_path(
            shared / "simulation_metadata.json", output_root
        ),
        "deconveil_counts_path": relative_path(
            deconveil / "counts.csv.gz", output_root
        ),
        "deconveil_cn_path": relative_path(
            deconveil / "copy_number_observed.csv.gz", output_root
        ),
        "deconveil_metadata_path": relative_path(
            deconveil / "metadata.csv", output_root
        ),
        "deconveil_size_factors_path": relative_path(
            deconveil / "size_factors.csv", output_root
        ),
        "deconveil_purity_path": relative_path(
            deconveil / "purity.csv", output_root
        ),
        "bdgdm_tumor_long_path": relative_path(
            bdgdm / "tumor_long.csv.gz", output_root
        ),
    }


# -----------------------------------------------------------------------------
# CLI and main runner
# -----------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Generate separate, truth-free simulation datasets for "
            "DeConveil and BDGDM."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--output-dir",
        default="generated_benchmark_datasets",
    )
    parser.add_argument(
        "--preset",
        choices=["smoke", "development", "manuscript"],
        default="smoke",
    )
    parser.add_argument(
        "--classes",
        choices=["shared", "extended"],
        default="shared",
    )
    parser.add_argument("--n-genes", type=int, default=None)
    parser.add_argument(
        "--sample-sizes",
        default=None,
        help="Comma-separated sizes used for both normal and tumour groups.",
    )
    parser.add_argument("--replicates", type=int, default=None)
    parser.add_argument(
        "--class-probabilities",
        default=None,
        help=(
            "Comma-separated CLASS=value entries, for example "
            "NEUTRAL=.2,DSG=.2,DIG=.2,DCG=.2,HYPER=.1,MIXED=.1"
        ),
    )
    parser.add_argument(
        "--cn-signals",
        default="moderate",
        help="Comma-separated weak, moderate, or strong values.",
    )
    parser.add_argument(
        "--cn-noise-rates",
        default="0.0",
        help="Comma-separated proportions of tumour gene-sample CN entries.",
    )
    parser.add_argument("--purity-low", type=float, default=1.0)
    parser.add_argument("--purity-high", type=float, default=1.0)
    parser.add_argument(
        "--purity-ranges",
        default=None,
        help=(
            "Optional comma-separated LOW:HIGH ranges, e.g. "
            "0.8:1.0,0.5:0.8. Overrides --purity-low/--purity-high."
        ),
    )
    parser.add_argument(
        "--dispersion-scale",
        type=float,
        default=1.0,
        help="Values above one increase overdispersion.",
    )
    parser.add_argument(
        "--dispersion-scales",
        default=None,
        help=(
            "Optional comma-separated dispersion scales. Overrides the "
            "single --dispersion-scale value when provided."
        ),
    )
    parser.add_argument(
        "--min-altered-support",
        type=int,
        default=5,
        help="Minimum true altered tumour samples per gene in reference simulations.",
    )
    parser.add_argument(
        "--min-neutral-support",
        type=int,
        default=3,
        help="Minimum true CN2 tumour samples per gene in reference simulations.",
    )
    parser.add_argument(
        "--include-null-scenario",
        action="store_true",
        help="Add matched all-NEUTRAL scenarios with CN variation but no dosage effect.",
    )
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument(
        "--save-latent-matrices",
        action="store_true",
        help="Also save true CN and expected-count matrices under shared/.",
    )
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        default="INFO",
    )
    return parser


def write_root_schema(output_root: Path) -> None:
    """Describe the stable file contracts for downstream method runners."""
    schema = {
        "deconveil": {
            "counts.csv.gz": "integer count matrix; rows=samples, columns=genes",
            "copy_number_observed.csv.gz": (
                "observed CN matrix; rows=samples, columns=genes"
            ),
            "metadata.csv": "sample metadata indexed by sample; contains condition",
            "size_factors.csv": "simulated sample size factors",
            "purity.csv": "sample purity; normal samples have purity zero",
        },
        "bdgdm": {
            "tumor_long.csv.gz": (
                "tumour-only long table with sample/gene/count/CN/purity/subtype; "
                "contains aliases sampleID, expr, and sf"
            )
        },
        "shared": {
            "truth.csv": (
                "gene-level latent classes and true parameters; never pass to methods"
            ),
            "simulation_metadata.json": "scenario, replicate, seed, and orientation",
        },
    }
    atomic_json_dump(schema, output_root / "input_schema.json")


def run_generation(args: argparse.Namespace) -> pd.DataFrame:
    output_root = Path(args.output_dir).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    scenarios = build_scenarios(args)

    config = {
        "arguments": vars(args),
        "scenarios": [asdict(scenario) for scenario in scenarios],
    }
    atomic_json_dump(config, output_root / "generator_config.json")
    write_root_schema(output_root)

    manifest_rows: list[dict[str, Any]] = []

    for scenario_number, scenario in enumerate(scenarios):
        LOGGER.info(
            "Scenario %s (%d/%d)",
            scenario.scenario_id,
            scenario_number + 1,
            len(scenarios),
        )

        for replicate in range(args.replicates):
            replicate_seed = (
                args.seed
                + scenario_number * 100_000
                + replicate
            )
            replicate_directory = (
                output_root
                / scenario.scenario_id
                / f"replicate_{replicate:03d}"
            )

            LOGGER.info(
                "Simulating replicate %d/%d with seed %d",
                replicate + 1,
                args.replicates,
                replicate_seed,
            )

            dataset = simulate_dataset(
                scenario,
                replicate=replicate,
                seed=replicate_seed,
            )

            row = write_replicate(
                dataset=dataset,
                output_root=output_root,
                replicate_directory=replicate_directory,
                save_latent_matrices=args.save_latent_matrices,
                overwrite=args.overwrite,
            )
            manifest_rows.append(row)

    manifest = pd.DataFrame(manifest_rows)
    atomic_csv_dump(
        manifest,
        output_root / "dataset_manifest.csv",
        index=False,
    )
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    apply_preset(args)

    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s | %(levelname)s | %(message)s",
    )

    try:
        manifest = run_generation(args)
    except Exception:
        LOGGER.exception("Dataset generation failed.")
        return 1

    LOGGER.info(
        "Generated %d scenario-replicate datasets under %s",
        len(manifest),
        Path(args.output_dir).expanduser().resolve(),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
