from __future__ import annotations

import os
import gc
import pickle
import traceback

from collections.abc import Iterable
from dataclasses import replace
from importlib.resources import files
from pathlib import Path
from time import perf_counter
from typing import Any

import numpy as np
import pandas as pd

from cmdstanpy import CmdStanModel
from joblib import Parallel, delayed, parallel_config
from tqdm.auto import tqdm


import bdgdm
from bdgdm import BDGDMConfig, fit_one_gene_bdgdm
from bdgdm.patient_scores import extract_dosage_draws_from_fits, PatientScoreConfig, compute_patient_scores, save_patient_score_result



# User configuration

DATA_PATH = Path(
    "/orfeo/cephfs/scratch/cdslab/kdavydzenka/"
    "venv/deconveil/test_data/crc"
)

INPUT_FILE = DATA_PATH / "crc_joint_long_cohort.csv"

OUTPUT_ROOT = Path(
    "/orfeo/cephfs/scratch/cdslab/kdavydzenka/"
    "venv/deconveil/DECONVEILp/results"
)

RUN_NAME = "mss_nuts_draws250_v1"

RUN_DIR = OUTPUT_ROOT / RUN_NAME
BATCH_DIR = RUN_DIR / "dosage_batches"
BATCH_LOG_DIR = RUN_DIR / "batch_logs"
PATIENT_SCORE_DIR = RUN_DIR / "patient_scores"

SUBTYPE = "MSS"

# Number of full CmdStan fit objects retained before extraction and deletion.
BATCH_SIZE = int(os.getenv("BDGDM_BATCH_SIZE", "50"))

# Number of genes fitted simultaneously.
#
# Each gene uses 4 Stan chains, so:
# N_JOBS=4 -> approximately 16 concurrent Stan chain processes.
N_JOBS = int(os.getenv("BDGDM_N_JOBS", "4"))

BASE_SEED = 123
N_DOSAGE_DRAWS = 250

# CSV loading
CSV_CHUNK_SIZE = 1_000_000

# Eligibility criteria
ET = 0.15
CN2_ALTERED_DISTANCE = 1.0 - ET

MIN_PATIENT_COVERAGE = 0.95
MIN_ALTERED = 15
MIN_NEUTRAL = 15
MIN_UNIQUE_CN = 3

# The contribution tensor can be large:
# patients x genes x posterior draws.
RETURN_GENE_CONTRIBUTIONS = False

# Saving posterior patient-score draws can also require substantial disk space.
SAVE_PATIENT_SCORE_DRAWS = False

COLUMNS_FOR_BDGDM = [
    "gene",
    "sampleID",
    "expr",
    "copies",
    "subtype",
    "purity",
    "ploidy",
    "sf",
]


# Utility functions

def current_rss_gib() -> float:
    """
    Return the current resident memory of this Python process on Linux.
    """
    status_path = Path("/proc/self/status")

    if not status_path.exists():
        return float("nan")

    with status_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("VmRSS:"):
                rss_kib = float(line.split()[1])
                return rss_kib / 1024**2

    return float("nan")


def report_memory(label: str) -> None:
    """
    Print current Python-process RSS.
    """
    rss = current_rss_gib()

    if np.isnan(rss):
        print(f"[memory] {label}: unavailable", flush=True)
    else:
        print(f"[memory] {label}: {rss:.2f} GiB", flush=True)


def save_pickle_atomic(
    value: Any,
    path: Path,
) -> None:
    """
    Save a pickle using an atomic final rename.

    An interrupted job should not leave a partially written final batch file.
    """
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = path.with_name(
        f".{path.name}.{os.getpid()}.tmp"
    )

    try:
        with temporary_path.open("wb") as handle:
            pickle.dump(
                value,
                handle,
                protocol=pickle.HIGHEST_PROTOCOL,
            )

        os.replace(temporary_path, path)

    finally:
        if temporary_path.exists():
            temporary_path.unlink()


def save_csv_atomic(
    dataframe: pd.DataFrame,
    path: Path,
) -> None:
    """
    Save a CSV using an atomic final rename.
    """
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = path.with_name(
        f".{path.name}.{os.getpid()}.tmp"
    )

    try:
        dataframe.to_csv(
            temporary_path,
            index=False,
        )

        os.replace(temporary_path, path)

    finally:
        if temporary_path.exists():
            temporary_path.unlink()


def load_subtype_data(
    csv_path: Path,
    subtype: str,
    usecols: list[str],
    chunksize: int,
) -> pd.DataFrame:
    """
    Read only the requested columns and retain only one molecular subtype.

    Reading in chunks avoids simultaneously retaining the complete MSI+MSS
    input table and the filtered MSS table.
    """
    if not csv_path.exists():
        raise FileNotFoundError(
            f"Input file does not exist: {csv_path}"
        )

    subtype_chunks: list[pd.DataFrame] = []

    reader = pd.read_csv(
        csv_path,
        usecols=usecols,
        chunksize=chunksize,
    )

    for chunk_number, chunk in enumerate(reader, start=1):
        subtype_mask = (
            chunk["subtype"]
            .astype(str)
            .eq(subtype)
        )

        subtype_chunk = (
            chunk.loc[subtype_mask, usecols]
            .copy()
        )

        if not subtype_chunk.empty:
            subtype_chunks.append(subtype_chunk)

        print(
            f"Loaded CSV chunk {chunk_number}; "
            f"retained {len(subtype_chunk):,} {subtype} rows",
            flush=True,
        )

        del chunk
        del subtype_chunk
        gc.collect()

    if not subtype_chunks:
        raise ValueError(
            f"No rows for subtype {subtype!r} were found."
        )

    data = pd.concat(subtype_chunks, ignore_index=True)

    del subtype_chunks
    gc.collect()

    data["gene"] = (data["gene"].astype(str).str.strip())
    data["sampleID"] = (data["sampleID"].astype(str).str.strip())
    data["subtype"] = (data["subtype"].astype(str).str.strip())

    return data


# Gene eligibility

def calculate_patient_statistics(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """
    Calculate patient-level CNA statistics.
    """
    patient_data = data[["sampleID", "subtype", "gene", "copies", "purity", "ploidy"]].copy()

    patient_data["ploidy_baseline"] = np.rint(patient_data["ploidy"])

    patient_data["altered_ploidy"] = (np.abs(patient_data["copies"] - patient_data["ploidy_baseline"]) > 0.5)

    patient_data["altered_cn2"] = (np.abs(patient_data["copies"] - 2.0) > CN2_ALTERED_DISTANCE)

    patient_stats = (
        patient_data
        .groupby(
            "sampleID",
            as_index=False,
            sort=False,
        )
        .agg(
            subtype=("subtype", "first"),
            purity=("purity", "first"),
            ploidy=("ploidy", "first"),
            n_genes=("gene", "nunique"),
            agf_ploidy=("altered_ploidy", "mean"),
            altered_fraction_cn2=("altered_cn2", "mean"),
        )
    )

    del patient_data
    gc.collect()

    return patient_stats


def calculate_gene_statistics(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """
    Calculate gene-level CN support in the complete MSS cohort.
    """
    support_data = data[["gene", "sampleID", "copies"]].copy()
    support_data["altered_cn2"] = (np.abs(support_data["copies"] - 2.0) > CN2_ALTERED_DISTANCE)
    support_data["gain_cn2"] = (support_data["copies"] > 2.0 + CN2_ALTERED_DISTANCE)
    support_data["loss_cn2"] = (support_data["copies"] < 2.0 - CN2_ALTERED_DISTANCE)
    support_data["cn_state"] = (np.rint(support_data["copies"]).astype("Int64"))
    n_patients_total = support_data["sampleID"].nunique()

    gene_stats = (
        support_data
        .groupby(
            "gene",
            as_index=False,
            sort=False,
        )
        .agg(
            n_patients=("sampleID", "nunique"),
            n_unique_cn=("cn_state", "nunique"),
            n_altered=("altered_cn2", "sum"),
            n_gain=("gain_cn2", "sum"),
            n_loss=("loss_cn2", "sum"),
            cn_mean=("copies", "mean"),
            cn_sd=("copies", "std"),
            cn_min=("copies", "min"),
            cn_max=("copies", "max"),
        )
    )

    gene_stats["n_neutral_cn2"] = (gene_stats["n_patients"] - gene_stats["n_altered"])
    gene_stats["patient_coverage"] = (gene_stats["n_patients"] / n_patients_total)
    gene_stats["altered_prevalence"] = (gene_stats["n_altered"] / gene_stats["n_patients"])
    gene_stats["neutral_prevalence"] = (gene_stats["n_neutral_cn2"] / gene_stats["n_patients"])

    del support_data
    gc.collect()

    return gene_stats


def select_eligible_genes(
    gene_stats: pd.DataFrame,
) -> tuple[pd.DataFrame, list[str]]:
    """
    Apply gene-level coverage and CN-support criteria.
    """
    eligible_gene_stats = (
        gene_stats.loc[
            (
                gene_stats["patient_coverage"]
                >= MIN_PATIENT_COVERAGE
            )
            & (
                gene_stats["n_altered"]
                >= MIN_ALTERED
            )
            & (
                gene_stats["n_neutral_cn2"]
                >= MIN_NEUTRAL
            )
            & (
                gene_stats["n_unique_cn"]
                >= MIN_UNIQUE_CN
            )
        ]
        .copy()
        .reset_index(drop=True)
    )

    eligible_genes = (
        eligible_gene_stats["gene"]
        .astype(str)
        .tolist()
    )

    return eligible_gene_stats, eligible_genes



# Gene-panel fitting

def fit_gene_panel(
    *,
    data: pd.DataFrame,
    genes: Iterable[str],
    model_single: CmdStanModel,
    model_subtype: CmdStanModel,
    config: BDGDMConfig,
    gene_col: str = "gene",
    subtype_col: str = "subtype",
    subtype_order: tuple[str, ...] | None = None,
    cna: str = "all",
    et: float = 0.15,
    min_aneup: int = 5,
    n_genes: int | None = None,
    base_seed: int = 123,
    n_jobs: int = 1,
    backend: str = "threading",
) -> tuple[dict[str, object], pd.DataFrame]:
    """
    Fit BDGDM independently for a limited batch of genes.

    This function should receive only a small batch, not all 15,000 genes.

    Parameters
    ----------
    n_jobs
        Number of genes fitted simultaneously.

    backend
        ``threading`` prevents Joblib from serializing and copying the
        complete batch table into separate Python worker processes.
        CmdStan chains are still external executable processes.
    """
    required_columns = {gene_col, subtype_col}

    missing_columns = required_columns.difference(data.columns)

    if missing_columns:
        raise ValueError("Missing required columns: "f"{sorted(missing_columns)}")

    if n_jobs < 1:
        raise ValueError(
            "n_jobs must be at least 1."
        )

    model_data = data.copy()

    model_data[gene_col] = (
        model_data[gene_col]
        .astype(str)
        .str.strip()
    )

    genes_to_fit = list(
        dict.fromkeys(
            str(gene).strip()
            for gene in genes
        )
    )

    if n_genes is not None:
        if n_genes <= 0:
            raise ValueError(
                "n_genes must be positive or None."
            )

        genes_to_fit = genes_to_fit[:n_genes]

    if not genes_to_fit:
        raise ValueError(
            "No genes were supplied to fit_gene_panel."
        )

    # Store row positions instead of creating thousands of
    # persistent gene-level DataFrames.
    gene_indices = (model_data.groupby(gene_col, sort=False).indices)

    missing_genes = [
        gene
        for gene in genes_to_fit
        if gene not in gene_indices
    ]

    if missing_genes:
        raise ValueError(
            f"{len(missing_genes)} requested genes were absent "
            f"from the batch data. "
            f"Examples: {missing_genes[:10]}"
        )

    n_total = len(genes_to_fit)

    print(f"Genes scheduled in batch: {n_total}", flush=True)

    print(f"Concurrent gene fits: {n_jobs}", flush=True)

    def fit_one_safe(
        gene_index: int,
        gene: str,
    ) -> dict[str, Any]:
        started = perf_counter()

        print(
            f"[{gene_index + 1}/{n_total}] "
            f"START gene={gene}",
            flush=True,
        )

        try:
            row_indices = gene_indices[gene]

            single_gene_data = (
                model_data.iloc[row_indices]
                .copy()
            )

            gene_config = replace(
                config,
                seed=base_seed + gene_index,
            )

            fit_result = fit_one_gene_bdgdm(
                single_gene_data,
                model_single=model_single,
                model_subtype=model_subtype,
                gene=gene,
                subtype_col=subtype_col,
                subtype_order=subtype_order,
                cna=cna,
                et=et,
                min_aneup=min_aneup,
                config=gene_config,
            )

            elapsed = perf_counter() - started

            print(
                f"[{gene_index + 1}/{n_total}] "
                f"END gene={gene}; "
                f"status=success; "
                f"elapsed={elapsed:.1f}s",
                flush=True,
            )

            return {
                "gene": gene,
                "success": True,
                "result": fit_result,
                "elapsed_seconds": elapsed,
                "error_type": None,
                "error": None,
                "traceback": None,
            }

        except Exception as exc:
            elapsed = perf_counter() - started
            traceback_text = traceback.format_exc()

            print(
                f"[{gene_index + 1}/{n_total}] "
                f"END gene={gene}; "
                f"status=failed; "
                f"elapsed={elapsed:.1f}s\n"
                f"{traceback_text}",
                flush=True,
            )

            return {
                "gene": gene,
                "success": False,
                "result": None,
                "elapsed_seconds": elapsed,
                "error_type": type(exc).__name__,
                "error": str(exc),
                "traceback": traceback_text,
            }

    indexed_genes = list(
        enumerate(genes_to_fit)
    )

    if n_jobs == 1:
        results = [
            fit_one_safe(
                gene_index,
                gene,
            )
            for gene_index, gene in tqdm(
                indexed_genes,
                total=n_total,
                desc="Fitting BDGDM genes",
            )
        ]

    else:
        results = Parallel(
            n_jobs=n_jobs,
            backend=backend,
            batch_size=1,
            pre_dispatch=n_jobs,
            verbose=10,
        )(
            delayed(fit_one_safe)(
                gene_index,
                gene,
            )
            for gene_index, gene in indexed_genes
        )

    fits = {
        result["gene"]: result["result"]
        for result in results
        if (
            result["success"]
            and result["result"] is not None
        )
    }

    fit_log = pd.DataFrame(
        [
            {
                key: value
                for key, value in result.items()
                if key != "result"
            }
            for result in results
        ]
    )

    print(
        f"Successful fits: {len(fits)}/{n_total}",
        flush=True,
    )

    print(
        f"Failed fits: {n_total - len(fits)}",
        flush=True,
    )

    return fits, fit_log


# Batch checkpoint functions

def get_batch_paths(
    batch_number: int,
) -> tuple[Path, Path]:
    """
    Return pickle and CSV paths for one batch.
    """
    batch_stem = f"mss_batch_{batch_number:04d}"

    batch_pickle_path = (
        BATCH_DIR
        / f"{batch_stem}.pkl"
    )

    batch_log_path = (
        BATCH_LOG_DIR
        / f"{batch_stem}_fit_log.csv"
    )

    return batch_pickle_path, batch_log_path


def load_and_validate_batch(
    batch_path: Path,
    expected_batch_number: int,
    expected_genes: list[str],
) -> dict[str, Any]:
    """
    Load an existing checkpoint and confirm that it corresponds
    to the current batch definition.
    """
    with batch_path.open("rb") as handle:
        payload = pickle.load(handle)

    required_keys = {
        "batch_number",
        "genes_requested",
        "dosage_draws",
        "fit_log",
    }

    missing_keys = required_keys.difference(
        payload.keys()
    )

    if missing_keys:
        raise ValueError(
            f"Invalid batch file {batch_path}: "
            f"missing keys {sorted(missing_keys)}"
        )

    if payload["batch_number"] != expected_batch_number:
        raise ValueError(
            f"Batch number mismatch in {batch_path}."
        )

    if payload["genes_requested"] != expected_genes:
        raise ValueError(
            f"Gene list mismatch in existing batch {batch_path}.\n"
            "Change RUN_NAME when eligibility criteria or "
            "model settings change."
        )

    if not isinstance(payload["dosage_draws"], dict):
        raise TypeError(
            f"dosage_draws is not a dictionary in {batch_path}."
        )

    if not isinstance(payload["fit_log"], pd.DataFrame):
        raise TypeError(
            f"fit_log is not a DataFrame in {batch_path}."
        )

    return payload


# Main analysis

def main() -> None:
    for directory in [
        RUN_DIR,
        BATCH_DIR,
        BATCH_LOG_DIR,
        PATIENT_SCORE_DIR,
    ]:
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    print("=" * 80, flush=True)
    print("BDGDM MSS patient-score workflow", flush=True)
    print(f"Run directory: {RUN_DIR}", flush=True)
    print(f"Batch size: {BATCH_SIZE}", flush=True)
    print(f"Concurrent gene fits: {N_JOBS}", flush=True)
    print(f"Stan chains per gene: 4", flush=True)
    print(
        "Approximate concurrent Stan chains: "
        f"{N_JOBS * 4}",
        flush=True,
    )
    print("=" * 80, flush=True)

    report_memory("before loading input")

    # -------------------------------------------------------------------------
    # Load MSS data only
    # -------------------------------------------------------------------------

    mss_scoring_df = load_subtype_data(
        csv_path=INPUT_FILE,
        subtype=SUBTYPE,
        usecols=COLUMNS_FOR_BDGDM,
        chunksize=CSV_CHUNK_SIZE,
    )

    print(
        f"MSS patients: "
        f"{mss_scoring_df['sampleID'].nunique():,}",
        flush=True,
    )

    print(
        f"MSS genes: "
        f"{mss_scoring_df['gene'].nunique():,}",
        flush=True,
    )

    print(
        f"MSS rows: {len(mss_scoring_df):,}",
        flush=True,
    )

    report_memory("after loading MSS data")

    # -------------------------------------------------------------------------
    # Patient and gene support statistics
    # -------------------------------------------------------------------------

    patient_stats = calculate_patient_statistics(
        mss_scoring_df
    )

    save_csv_atomic(
        patient_stats,
        RUN_DIR / "mss_patient_cna_statistics.csv",
    )

    gene_stats = calculate_gene_statistics(
        mss_scoring_df
    )

    eligible_gene_stats, eligible_genes = (
        select_eligible_genes(gene_stats)
    )

    save_csv_atomic(
        gene_stats,
        RUN_DIR / "mss_all_gene_support_statistics.csv",
    )

    save_csv_atomic(
        eligible_gene_stats,
        RUN_DIR / "mss_eligible_gene_statistics.csv",
    )

    print(
        f"Eligible genes: {len(eligible_genes):,}",
        flush=True,
    )

    if not eligible_genes:
        raise RuntimeError(
            "No genes passed the eligibility criteria."
        )

    del patient_stats
    del gene_stats
    del eligible_gene_stats
    gc.collect()

    report_memory("after eligibility filtering")

    # -------------------------------------------------------------------------
    # Build global row-index map once
    #
    # This prevents scanning the full long table with .isin() for every batch.
    # -------------------------------------------------------------------------

    full_gene_indices = (
        mss_scoring_df
        .groupby(
            "gene",
            sort=False,
        )
        .indices
    )

    missing_index_genes = [
        gene
        for gene in eligible_genes
        if gene not in full_gene_indices
    ]

    if missing_index_genes:
        raise RuntimeError(
            f"{len(missing_index_genes)} eligible genes are missing "
            f"from the row-index map."
        )

    # -------------------------------------------------------------------------
    # Compile or load Stan executables
    # -------------------------------------------------------------------------

    stan_dir = files("bdgdm").joinpath("stan")

    model_single = CmdStanModel(
        stan_file=str(
            stan_dir.joinpath(
                "bdgdm_single.stan"
            )
        )
    )

    model_subtype = CmdStanModel(
        stan_file=str(
            stan_dir.joinpath(
                "bdgdm_subtype.stan"
            )
        )
    )

    config = BDGDMConfig(
        engine="nuts",
        chains=4,
        iter_warmup=1000,
        iter_sampling=1000,
        adapt_delta=0.90,
        max_treedepth=12,
        seed=BASE_SEED,
        return_ppc=False,
        save_draws=False,
        save_summary=False,
    )

    # -------------------------------------------------------------------------
    # Fit genes in resumable batches
    # -------------------------------------------------------------------------

    n_eligible = len(eligible_genes)
    n_batches = (
        n_eligible + BATCH_SIZE - 1
    ) // BATCH_SIZE

    print(
        f"Number of batches: {n_batches}",
        flush=True,
    )

    for batch_number, start in enumerate(
        range(
            0,
            n_eligible,
            BATCH_SIZE,
        )
    ):
        stop = min(
            start + BATCH_SIZE,
            n_eligible,
        )

        batch_genes = eligible_genes[start:stop]

        batch_pickle_path, batch_log_path = (
            get_batch_paths(batch_number)
        )

        print("\n" + "=" * 80, flush=True)

        print(
            f"Batch {batch_number + 1}/{n_batches}: "
            f"genes {start + 1}-{stop} "
            f"of {n_eligible}",
            flush=True,
        )

        # Resume completed batches.
        if batch_pickle_path.exists():
            payload = load_and_validate_batch(
                batch_path=batch_pickle_path,
                expected_batch_number=batch_number,
                expected_genes=batch_genes,
            )

            if not batch_log_path.exists():
                save_csv_atomic(
                    payload["fit_log"],
                    batch_log_path,
                )

            print(
                f"Batch already complete; skipping. "
                f"Usable dosage fits: "
                f"{len(payload['dosage_draws'])}",
                flush=True,
            )

            del payload
            gc.collect()
            continue

        report_memory(
            f"before batch {batch_number}"
        )

        # Efficiently retrieve rows for the current genes without
        # scanning all rows with DataFrame.isin() on every batch.
        batch_row_indices = np.concatenate(
            [
                full_gene_indices[gene]
                for gene in batch_genes
            ]
        )

        batch_data = (
            mss_scoring_df
            .iloc[batch_row_indices]
            .copy()
            .reset_index(drop=True)
        )

        del batch_row_indices
        gc.collect()

        # BASE_SEED + start ensures every gene receives the same seed
        # regardless of batch size:
        #
        # gene seed = BASE_SEED + global gene index
        batch_fits, batch_fit_log = fit_gene_panel(
            data=batch_data,
            genes=batch_genes,
            model_single=model_single,
            model_subtype=model_subtype,
            config=config,
            subtype_order=(SUBTYPE,),
            n_genes=None,
            base_seed=BASE_SEED + start,
            n_jobs=N_JOBS,
            backend="threading",
        )

        report_memory(
            f"after fitting batch {batch_number}"
        )

        # Extract only the compact posterior dosage draws needed later.
        batch_dosage_draws = extract_dosage_draws_from_fits(
            fits=batch_fits,
            training_data=batch_data,
            gene_col="gene",
            subtype_col="subtype",
            cn_col="copies",
            n_draws=N_DOSAGE_DRAWS,
            random_state=BASE_SEED + start,
            require_converged=True,
            skip_failed=True,
        )

        print(
            f"Batch {batch_number}: "
            f"{len(batch_dosage_draws)}/"
            f"{len(batch_genes)} genes produced usable draws",
            flush=True,
        )

        batch_payload = {
            "run_name": RUN_NAME,
            "subtype": SUBTYPE,
            "batch_number": batch_number,
            "start_index": start,
            "stop_index": stop,
            "genes_requested": batch_genes,
            "n_draws": N_DOSAGE_DRAWS,
            "dosage_draws": batch_dosage_draws,
            "fit_log": batch_fit_log,
        }

        # The pickle is the primary completion checkpoint.
        save_pickle_atomic(
            batch_payload,
            batch_pickle_path,
        )

        save_csv_atomic(
            batch_fit_log,
            batch_log_path,
        )

        # Critical memory cleanup:
        # remove all complete CmdStan fits before starting the next batch.
        del batch_payload
        del batch_dosage_draws
        del batch_fits
        del batch_fit_log
        del batch_data

        gc.collect()

        report_memory(
            f"after deleting batch {batch_number} fits"
        )

    # -------------------------------------------------------------------------
    # Reconstruct compact dosage-draw dictionary
    # -------------------------------------------------------------------------

    print("\n" + "=" * 80, flush=True)
    print("Loading dosage-draw checkpoints", flush=True)

    dosage_draws: dict[str, Any] = {}
    fit_log_frames: list[pd.DataFrame] = []

    for batch_number, start in enumerate(
        range(
            0,
            n_eligible,
            BATCH_SIZE,
        )
    ):
        stop = min(
            start + BATCH_SIZE,
            n_eligible,
        )

        expected_genes = eligible_genes[start:stop]

        batch_pickle_path, _ = get_batch_paths(
            batch_number
        )

        if not batch_pickle_path.exists():
            raise FileNotFoundError(
                f"Missing completed batch: {batch_pickle_path}"
            )

        payload = load_and_validate_batch(
            batch_path=batch_pickle_path,
            expected_batch_number=batch_number,
            expected_genes=expected_genes,
        )

        batch_draws = payload["dosage_draws"]

        duplicated_genes = (
            dosage_draws.keys()
            & batch_draws.keys()
        )

        if duplicated_genes:
            raise ValueError(
                "Duplicated genes found across batch files: "
                f"{list(duplicated_genes)[:10]}"
            )

        dosage_draws.update(batch_draws)
        fit_log_frames.append(payload["fit_log"])

        print(
            f"Loaded batch {batch_number + 1}/{n_batches}; "
            f"cumulative usable genes: "
            f"{len(dosage_draws):,}",
            flush=True,
        )

        del payload
        del batch_draws

        if (
            (batch_number + 1) % 20 == 0
            or batch_number + 1 == n_batches
        ):
            gc.collect()
            report_memory(
                f"after loading {batch_number + 1} batches"
            )

    fit_log = pd.concat(
        fit_log_frames,
        ignore_index=True,
    )

    save_csv_atomic(
        fit_log,
        RUN_DIR / "mss_complete_fit_log.csv",
    )

    print(
        f"Pre-fit eligible genes: {len(eligible_genes):,}",
        flush=True,
    )

    print(
        f"Genes with usable dosage draws: "
        f"{len(dosage_draws):,}",
        flush=True,
    )

    del fit_log
    del fit_log_frames
    del full_gene_indices
    gc.collect()

    # -------------------------------------------------------------------------
    # Patient scoring
    # -------------------------------------------------------------------------

    print("\n" + "=" * 80, flush=True)
    print("Computing MSS patient scores", flush=True)

    usable_genes = set(dosage_draws)

    # Patient scoring uses CN and subtype information. Selecting only
    # required columns avoids duplicating expression, purity, ploidy,
    # and size-factor columns.
    scoring_columns = [
        "sampleID",
        "gene",
        "copies",
        "subtype",
    ]

    score_mask = (
        mss_scoring_df["gene"]
        .isin(usable_genes)
    )

    patient_score_data = (
        mss_scoring_df.loc[
            score_mask,
            scoring_columns,
        ]
        .copy()
        .reset_index(drop=True)
    )

    del score_mask
    del usable_genes

    # The complete training table is no longer needed.
    del mss_scoring_df
    gc.collect()

    report_memory("before patient-score calculation")

    score_result = compute_patient_scores(
        data=patient_score_data,
        dosage_draws=dosage_draws,
        config=PatientScoreConfig(
            sample_col="sampleID",
            gene_col="gene",
            cn_col="copies",
            subtype_col="subtype",
            et=ET,
            hyper_multiplier=1.50,
            require_cn_support=False,
            return_gene_contributions=RETURN_GENE_CONTRIBUTIONS,
        ),
    )

    report_memory("after patient-score calculation")

    saved_paths = save_patient_score_result(
        result=score_result,
        output_dir=PATIENT_SCORE_DIR,
        prefix="mss",
        save_draws=SAVE_PATIENT_SCORE_DRAWS,
    )

    print("\nSaved patient-score outputs:", flush=True)

    for name, path in saved_paths.items():
        print(
            f"{name}: {path}",
            flush=True,
        )

    print("\nWorkflow completed successfully.", flush=True)


if __name__ == "__main__":
    main()
