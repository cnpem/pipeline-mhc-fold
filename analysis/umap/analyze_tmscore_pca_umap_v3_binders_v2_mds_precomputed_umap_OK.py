#!/usr/bin/env python3

import os
import re
import argparse
import numpy as np
import pandas as pd

from sklearn.decomposition import PCA

try:
    import umap
except ImportError:
    umap = None


# ------------------------------------------------------------
# ID cleaning
# ------------------------------------------------------------
def clean_chain_id(value):
    """
    Normalize a chain identifier.

    Examples
    --------
    D       -> D
    chainD  -> D
    d       -> D
    """

    value = str(value).strip()

    if value.lower().startswith("chain"):
        value = value[5:]

    return value.upper()


def clean_structure_id(filename):
    """
    Extract the PDB ID and chain from a TM-align filename.

    Expected filename format
    ------------------------
    1ao7_binder_chainD.pdb

    Examples
    --------
    1ao7_binder_chainD.pdb -> 1ao7_D
    3gsn_binder_chainB.pdb -> 3gsn_B
    3gsn_binder_chainC.pdb -> 3gsn_C
    """

    basename = os.path.basename(str(filename)).strip()
    basename_without_extension = os.path.splitext(basename)[0]

    pdb_match = re.match(
        r"^([^_]+)",
        basename_without_extension
    )

    if not pdb_match:
        raise ValueError(
            f"Could not extract PDB ID from filename: {filename}"
        )

    pdb_id = pdb_match.group(1).lower()

    chain_match = re.search(
        r"(?:^|_)chain([^_]+)(?:_|$)",
        basename_without_extension,
        flags=re.IGNORECASE
    )

    if not chain_match:
        raise ValueError(
            f"Could not extract chain from filename: {filename}. "
            "Expected a pattern such as '_chainD'."
        )

    chain_id = clean_chain_id(
        chain_match.group(1)
    )

    return f"{pdb_id}_{chain_id}"


def clean_annotation_id(pdb_id, new_chain):
    """
    Build the same identifier from the annotation table.

    Examples
    --------
    pdb_id=1QSE, new_chain=E -> 1qse_E
    pdb_id=1QSE, new_chain=D -> 1qse_D
    """

    pdb_id = str(pdb_id).strip().lower()
    chain_id = clean_chain_id(new_chain)

    return f"{pdb_id}_{chain_id}"


# ------------------------------------------------------------
# Annotation reading
# ------------------------------------------------------------
def read_csv_auto(path):
    """
    Read a comma- or semicolon-separated CSV file.
    """

    errors = []

    for separator in [",", ";"]:
        try:
            df = pd.read_csv(
                path,
                sep=separator,
                dtype=str,
                encoding="utf-8-sig",
                engine="python"
            )

            if len(df.columns) > 1:
                unnamed_columns = [
                    column
                    for column in df.columns
                    if str(column).strip() == ""
                    or str(column).lower().startswith("unnamed")
                ]

                if unnamed_columns:
                    df = df.drop(
                        columns=unnamed_columns
                    )

                return df

        except Exception as error:
            errors.append(str(error))

    raise ValueError(
        f"Could not read annotation file: {path}\n"
        f"Errors: {errors}"
    )


def read_annotation_table(path):
    """
    Read the PDB-chain annotation table.

    Required columns
    ----------------
    pdb_id
    new_chain
    classification
    mapped_class
    mapped_superclass

    Optional retained columns
    -------------------------
    original_chain
    uniprot_id
    organism
    """

    df = read_csv_auto(path)

    required_columns = {
        "pdb_id",
        "new_chain",
        "classification",
        "mapped_class",
        "mapped_superclass"
    }

    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(
            f"Annotation file is missing columns: "
            f"{missing_columns}. "
            f"Available columns: {list(df.columns)}"
        )

    df = df.copy()

    df["pdb_id"] = (
        df["pdb_id"]
        .astype(str)
        .str.strip()
        .str.lower()
    )

    df["new_chain"] = (
        df["new_chain"]
        .apply(clean_chain_id)
    )

    df["id"] = df.apply(
        lambda row: clean_annotation_id(
            row["pdb_id"],
            row["new_chain"]
        ),
        axis=1
    )

    df["source"] = "pdb"

    # Keep compatibility with the plotting script.
    df["gene_name"] = df["classification"]

    optional_columns = [
        "original_chain",
        "uniprot_id",
        "organism"
    ]

    for column in optional_columns:
        if column not in df.columns:
            df[column] = np.nan

    if "original_chain" in df.columns:
        df["original_chain"] = (
            df["original_chain"]
            .apply(
                lambda value: (
                    clean_chain_id(value)
                    if pd.notna(value)
                    and str(value).strip() != ""
                    else np.nan
                )
            )
        )

    keep_columns = [
        "id",
        "source",
        "pdb_id",
        "new_chain",
        "original_chain",
        "uniprot_id",
        "organism",
        "classification",
        "gene_name",
        "mapped_class",
        "mapped_superclass"
    ]

    df = df[keep_columns].copy()

    # Remove completely duplicated rows.
    df = df.drop_duplicates()

    duplicated_ids = df[
        df.duplicated(
            subset=["id"],
            keep=False
        )
    ].copy()

    if not duplicated_ids.empty:
        duplicated_count = (
            duplicated_ids["id"].nunique()
        )

        print(
            f"[!] {duplicated_count} PDB-chain IDs have "
            "multiple annotation rows."
        )

        duplicate_file_preview = (
            duplicated_ids[
                [
                    "id",
                    "pdb_id",
                    "new_chain",
                    "classification",
                    "mapped_class",
                    "mapped_superclass"
                ]
            ]
            .sort_values("id")
        )

        print(
            duplicate_file_preview
            .head(20)
            .to_string(index=False)
        )

        print(
            "[!] Only the first annotation row for each "
            "PDB-chain ID will be retained."
        )

    df = df.drop_duplicates(
        subset=["id"],
        keep="first"
    )

    return df


def build_metadata(pdb_annotation=None):
    """
    Build metadata from the PDB annotation file.
    """

    if not pdb_annotation:
        return None

    return read_annotation_table(
        pdb_annotation
    )


# ------------------------------------------------------------
# TM-score matrix
# ------------------------------------------------------------
def build_tmscore_matrix(tmscore_csv):
    """
    Build a symmetric TM-score matrix.

    Expected input columns
    ----------------------
    file1
    file2
    tm_score_avg

    Other columns, such as rmsd and status, are retained in the
    input but are not used to construct the TM-score matrix.
    """

    df = pd.read_csv(
        tmscore_csv,
        encoding="utf-8-sig"
    )

    required_columns = {
        "file1",
        "file2",
        "tm_score_avg"
    }

    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(
            f"TM-score CSV is missing columns: "
            f"{missing_columns}. "
            f"Available columns: {list(df.columns)}"
        )

    if "status" in df.columns:
        total_rows = len(df)

        df = df[
            df["status"]
            .astype(str)
            .str.strip()
            .str.lower()
            .eq("ok")
        ].copy()

        removed_status = total_rows - len(df)

        if removed_status > 0:
            print(
                f"[!] Ignoring {removed_status} TM-align rows "
                "whose status is not 'ok'."
            )

    df["tm_score_avg"] = pd.to_numeric(
        df["tm_score_avg"],
        errors="coerce"
    )

    invalid_scores = (
        df["tm_score_avg"]
        .isna()
        .sum()
    )

    if invalid_scores > 0:
        print(
            f"[!] Ignoring {invalid_scores} rows with "
            "missing or invalid TM-scores."
        )

    df = df[
        df["tm_score_avg"].notna()
    ].copy()

    if df.empty:
        raise ValueError(
            "No valid TM-score rows remain after filtering."
        )

    extraction_errors = []

    def extract_id_safely(filename):
        try:
            return clean_structure_id(filename)

        except ValueError as error:
            extraction_errors.append(str(error))
            return np.nan

    df["id1"] = (
        df["file1"]
        .apply(extract_id_safely)
    )

    df["id2"] = (
        df["file2"]
        .apply(extract_id_safely)
    )

    invalid_ids = (
        df["id1"].isna()
        | df["id2"].isna()
    )

    if invalid_ids.any():
        invalid_count = int(
            invalid_ids.sum()
        )

        print(
            f"[!] Ignoring {invalid_count} rows whose "
            "PDB-chain ID could not be extracted."
        )

        for error in extraction_errors[:10]:
            print(f"    {error}")

        df = df[~invalid_ids].copy()

    if df.empty:
        raise ValueError(
            "No valid TM-align rows remain after "
            "extracting PDB-chain IDs."
        )

    ids = sorted(
        set(df["id1"]).union(
            set(df["id2"])
        )
    )

    if len(ids) < 2:
        raise ValueError(
            "Fewer than two PDB-chain IDs were found "
            "in the TM-score CSV."
        )

    matrix = pd.DataFrame(
        np.zeros(
            (len(ids), len(ids)),
            dtype=float
        ),
        index=ids,
        columns=ids
    )

    duplicate_pairs = 0
    observed_pairs = set()

    for row in df.itertuples(index=False):
        id1 = row.id1
        id2 = row.id2
        score = float(row.tm_score_avg)

        pair_key = tuple(
            sorted((id1, id2))
        )

        if pair_key in observed_pairs:
            duplicate_pairs += 1

        observed_pairs.add(pair_key)

        matrix.loc[id1, id2] = score
        matrix.loc[id2, id1] = score

    if duplicate_pairs > 0:
        print(
            f"[!] Found {duplicate_pairs} repeated "
            "PDB-chain comparisons."
        )

        print(
            "[!] The last TM-score observed for each repeated "
            "pair was retained."
        )

    np.fill_diagonal(
        matrix.values,
        1.0
    )

    return matrix


# ------------------------------------------------------------
# Feature weighting
# ------------------------------------------------------------
def weight_feature_columns(
    feature_matrix,
    metadata,
    group_column="mapped_class",
    method="sqrt"
):
    """
    Weight TM-score feature columns according to group size.

    Each column corresponds to a reference structure. If that
    structure belongs to group g containing n_g structures, the
    column is multiplied by one of the following weights:

    sqrt   -> 1 / sqrt(n_g)
    linear -> 1 / n_g

    Rows are not weighted. Therefore, all structures remain as
    observations, while overrepresented groups contribute less
    redundantly to the feature space.

    Returns
    -------
    weighted_matrix : pandas.DataFrame
    weight_summary  : pandas.DataFrame
    column_info     : pandas.DataFrame
    """

    if group_column not in metadata.columns:
        raise ValueError(
            f"Weighting column '{group_column}' was not found in "
            f"the metadata. Available columns: {list(metadata.columns)}"
        )

    if method not in {"sqrt", "linear"}:
        raise ValueError(
            "Weighting method must be 'sqrt' or 'linear'."
        )

    metadata_by_id = metadata.set_index("id")

    missing_metadata_ids = [
        structure_id
        for structure_id in feature_matrix.columns
        if structure_id not in metadata_by_id.index
    ]

    if missing_metadata_ids:
        raise ValueError(
            f"{len(missing_metadata_ids)} feature columns do not "
            "have metadata and cannot be weighted. Examples: "
            f"{missing_metadata_ids[:10]}"
        )

    column_groups = (
        metadata_by_id
        .loc[feature_matrix.columns, group_column]
        .copy()
    )

    missing_group = (
        column_groups.isna()
        | column_groups.astype(str).str.strip().eq("")
        | column_groups.astype(str).str.lower().eq("nan")
    )

    if missing_group.any():
        missing_ids = column_groups.index[missing_group].tolist()

        raise ValueError(
            f"{len(missing_ids)} feature columns have missing values "
            f"in '{group_column}' and cannot be weighted. Examples: "
            f"{missing_ids[:10]}"
        )

    column_groups = column_groups.astype(str).str.strip()

    group_counts = column_groups.value_counts().sort_index()

    if method == "sqrt":
        group_weights = 1.0 / np.sqrt(group_counts.astype(float))
    else:
        group_weights = 1.0 / group_counts.astype(float)

    column_weights = column_groups.map(group_weights)

    if column_weights.isna().any():
        raise ValueError(
            "At least one feature column could not be assigned a weight."
        )

    weighted_matrix = feature_matrix.multiply(
        column_weights,
        axis=1
    )

    weight_summary = pd.DataFrame({
        group_column: group_counts.index,
        "n_members": group_counts.values,
        "weighting_method": method,
        "weight": group_weights.loc[group_counts.index].values
    })

    column_info = pd.DataFrame({
        "id": feature_matrix.columns,
        group_column: column_groups.loc[feature_matrix.columns].values,
        "weight": column_weights.loc[feature_matrix.columns].values
    })

    return weighted_matrix, weight_summary, column_info



# ------------------------------------------------------------
# Classical multidimensional scaling (PCoA)
# ------------------------------------------------------------
def build_tmscore_distance_matrix(tmscore_matrix):
    """
    Convert a symmetric TM-score similarity matrix to distances.

    The distance is defined as:

        distance = 1 - TM-score

    The resulting matrix is symmetrized and its diagonal is set
    to zero. Values are clipped to [0, 1] to avoid tiny numerical
    excursions outside the expected TM-score range.
    """

    if tmscore_matrix.shape[0] != tmscore_matrix.shape[1]:
        raise ValueError(
            "Classical MDS requires a square TM-score matrix."
        )

    if list(tmscore_matrix.index) != list(tmscore_matrix.columns):
        raise ValueError(
            "TM-score matrix row and column IDs must be identical "
            "and in the same order for classical MDS."
        )

    similarity = tmscore_matrix.astype(float).copy()

    if not np.isfinite(similarity.values).all():
        raise ValueError(
            "TM-score matrix contains missing or non-finite values."
        )

    similarity_values = np.clip(
        similarity.values,
        0.0,
        1.0
    )

    similarity_values = (
        similarity_values + similarity_values.T
    ) / 2.0

    np.fill_diagonal(
        similarity_values,
        1.0
    )

    distance_values = 1.0 - similarity_values

    np.fill_diagonal(
        distance_values,
        0.0
    )

    return pd.DataFrame(
        distance_values,
        index=tmscore_matrix.index,
        columns=tmscore_matrix.columns
    )


def run_classical_mds(distance_matrix, n_components=2):
    """
    Run classical metric multidimensional scaling.

    This method is also commonly called principal coordinates
    analysis (PCoA). It operates directly on the pairwise distance
    matrix rather than treating each TM-score profile as a feature
    vector.

    Returns
    -------
    coordinates_df : pandas.DataFrame
        MDS coordinates for every structure.
    eigenvalues_df : pandas.DataFrame
        All eigenvalues of the double-centered matrix, including
        negative eigenvalues that indicate non-Euclidean distances.
    summary : dict
        Diagnostic quantities for reporting.
    """

    if distance_matrix.shape[0] != distance_matrix.shape[1]:
        raise ValueError(
            "Classical MDS requires a square distance matrix."
        )

    if list(distance_matrix.index) != list(distance_matrix.columns):
        raise ValueError(
            "Distance matrix row and column IDs must be identical "
            "and in the same order."
        )

    n_samples = distance_matrix.shape[0]

    if n_components < 1:
        raise ValueError(
            "MDS requires at least one component."
        )

    if n_components >= n_samples:
        raise ValueError(
            f"MDS requested {n_components} components, but fewer "
            f"than {n_samples} components must be requested."
        )

    distances = distance_matrix.values.astype(float)

    if not np.isfinite(distances).all():
        raise ValueError(
            "Distance matrix contains missing or non-finite values."
        )

    if np.any(distances < -1e-12):
        raise ValueError(
            "Distance matrix contains negative distances."
        )

    distances = np.maximum(distances, 0.0)
    distances = (distances + distances.T) / 2.0
    np.fill_diagonal(distances, 0.0)

    squared_distances = distances ** 2

    centering = (
        np.eye(n_samples)
        - np.ones((n_samples, n_samples)) / n_samples
    )

    gram_matrix = (
        -0.5
        * centering
        @ squared_distances
        @ centering
    )

    eigenvalues, eigenvectors = np.linalg.eigh(gram_matrix)

    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    tolerance = (
        np.finfo(float).eps
        * max(gram_matrix.shape)
        * max(abs(eigenvalues[0]), 1.0)
    )

    positive_mask = eigenvalues > tolerance
    positive_eigenvalues = eigenvalues[positive_mask]
    positive_eigenvectors = eigenvectors[:, positive_mask]

    if len(positive_eigenvalues) < n_components:
        raise ValueError(
            f"Only {len(positive_eigenvalues)} positive classical-MDS "
            f"dimensions were available, but {n_components} were requested."
        )

    coordinates = (
        positive_eigenvectors[:, :n_components]
        * np.sqrt(positive_eigenvalues[:n_components])
    )

    positive_sum = positive_eigenvalues.sum()
    absolute_sum = np.abs(eigenvalues).sum()

    coordinate_columns = [
        f"MDS{i + 1}"
        for i in range(n_components)
    ]

    coordinates_df = pd.DataFrame(
        coordinates,
        index=distance_matrix.index,
        columns=coordinate_columns
    )

    for index in range(n_components):
        coordinates_df[
            f"positive_eigenvalue_fraction_MDS{index + 1}"
        ] = (
            positive_eigenvalues[index] / positive_sum
            if positive_sum > 0
            else np.nan
        )

    coordinates_df.insert(
        0,
        "id",
        distance_matrix.index
    )

    eigenvalue_ranks = np.arange(1, len(eigenvalues) + 1)

    eigenvalues_df = pd.DataFrame({
        "rank": eigenvalue_ranks,
        "eigenvalue": eigenvalues,
        "is_positive": positive_mask,
        "fraction_of_positive_eigenvalues": [
            value / positive_sum if value > tolerance and positive_sum > 0 else 0.0
            for value in eigenvalues
        ],
        "fraction_of_absolute_eigenvalues": [
            abs(value) / absolute_sum if absolute_sum > 0 else np.nan
            for value in eigenvalues
        ]
    })

    negative_eigenvalues = eigenvalues[eigenvalues < -tolerance]

    summary = {
        "n_samples": int(n_samples),
        "n_positive_eigenvalues": int(positive_mask.sum()),
        "n_negative_eigenvalues": int(len(negative_eigenvalues)),
        "sum_positive_eigenvalues": float(positive_sum),
        "sum_absolute_negative_eigenvalues": float(
            np.abs(negative_eigenvalues).sum()
        ),
        "negative_to_positive_eigenvalue_ratio": float(
            np.abs(negative_eigenvalues).sum() / positive_sum
        ) if positive_sum > 0 else np.nan,
        "fraction_positive_explained_by_selected_dimensions": float(
            positive_eigenvalues[:n_components].sum() / positive_sum
        ) if positive_sum > 0 else np.nan
    }

    return coordinates_df, eigenvalues_df, summary


# ------------------------------------------------------------
# PCA
# ------------------------------------------------------------
def run_pca(feature_matrix, n_components=2):
    """
    Run PCA using each PDB-chain TM-score profile as features.
    """

    maximum_components = min(
        feature_matrix.shape[0],
        feature_matrix.shape[1]
    )

    if n_components > maximum_components:
        raise ValueError(
            f"PCA requested {n_components} components, "
            f"but the maximum allowed is "
            f"{maximum_components}."
        )

    pca = PCA(
        n_components=n_components
    )

    coordinates = pca.fit_transform(
        feature_matrix.values
    )

    component_columns = [
        f"PC{i + 1}"
        for i in range(n_components)
    ]

    output = pd.DataFrame(
        coordinates,
        index=feature_matrix.index,
        columns=component_columns
    )

    for index, explained_variance in enumerate(
        pca.explained_variance_ratio_
    ):
        output[
            f"explained_variance_PC{index + 1}"
        ] = explained_variance

    output.insert(
        0,
        "id",
        feature_matrix.index
    )

    return output


# ------------------------------------------------------------
# UMAP
# ------------------------------------------------------------
def run_umap_features(
    feature_matrix,
    n_neighbors=15,
    min_dist=0.1,
    random_state=42
):
    """Run UMAP on TM-score profile vectors using Euclidean distance."""

    if umap is None:
        raise ImportError(
            "UMAP is not installed. Install it with:\n"
            "pip install umap-learn"
        )

    number_of_samples = feature_matrix.shape[0]

    if number_of_samples < 3:
        raise ValueError(
            "UMAP requires at least three PDB-chain samples."
        )

    effective_neighbors = min(n_neighbors, number_of_samples - 1)

    if effective_neighbors < 2:
        raise ValueError(
            "UMAP requires at least two neighbors."
        )

    if effective_neighbors != n_neighbors:
        print(
            f"[!] Reducing UMAP n_neighbors from {n_neighbors} "
            f"to {effective_neighbors} because of the sample size."
        )

    reducer = umap.UMAP(
        n_components=2,
        n_neighbors=effective_neighbors,
        min_dist=min_dist,
        metric="euclidean",
        random_state=random_state
    )

    coordinates = reducer.fit_transform(feature_matrix.values)

    output = pd.DataFrame(
        coordinates,
        index=feature_matrix.index,
        columns=["UMAP1", "UMAP2"]
    )
    output.insert(0, "id", feature_matrix.index)
    return output


def run_umap_precomputed(
    distance_matrix,
    n_neighbors=15,
    min_dist=0.1,
    random_state=42
):
    """Run UMAP directly on a precomputed pairwise distance matrix."""

    if umap is None:
        raise ImportError(
            "UMAP is not installed. Install it with:\n"
            "pip install umap-learn"
        )

    if distance_matrix.shape[0] != distance_matrix.shape[1]:
        raise ValueError(
            "Precomputed UMAP requires a square distance matrix."
        )

    if list(distance_matrix.index) != list(distance_matrix.columns):
        raise ValueError(
            "Distance matrix row and column IDs must be identical "
            "and in the same order."
        )

    number_of_samples = distance_matrix.shape[0]

    if number_of_samples < 3:
        raise ValueError(
            "UMAP requires at least three PDB-chain samples."
        )

    effective_neighbors = min(n_neighbors, number_of_samples - 1)

    if effective_neighbors < 2:
        raise ValueError(
            "UMAP requires at least two neighbors."
        )

    if effective_neighbors != n_neighbors:
        print(
            f"[!] Reducing UMAP n_neighbors from {n_neighbors} "
            f"to {effective_neighbors} because of the sample size."
        )

    distances = distance_matrix.values.astype(float)

    if not np.isfinite(distances).all():
        raise ValueError(
            "Distance matrix contains missing or non-finite values."
        )

    if np.any(distances < -1e-12):
        raise ValueError(
            "Distance matrix contains negative values."
        )

    distances = np.maximum(distances, 0.0)
    distances = (distances + distances.T) / 2.0
    np.fill_diagonal(distances, 0.0)

    reducer = umap.UMAP(
        n_components=2,
        n_neighbors=effective_neighbors,
        min_dist=min_dist,
        metric="precomputed",
        random_state=random_state
    )

    coordinates = reducer.fit_transform(distances)

    output = pd.DataFrame(
        coordinates,
        index=distance_matrix.index,
        columns=["UMAP1", "UMAP2"]
    )
    output.insert(0, "id", distance_matrix.index)
    return output


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=(
            "Build a symmetric TM-score feature matrix using "
            "PDB-chain identifiers, subset it with annotations, "
            "and run PCA, classical MDS, and/or UMAP."
        )
    )

    parser.add_argument(
        "--tmscore-csv",
        required=True,
        help=(
            "All-vs-all TM-align result CSV containing "
            "file1, file2, tm_score_avg, and optionally "
            "rmsd and status."
        )
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        help=(
            "Directory where output files will be saved."
        )
    )

    parser.add_argument(
        "--pdb-annotation",
        default=None,
        help=(
            "Annotation CSV containing pdb_id, new_chain, "
            "classification, mapped_class, and "
            "mapped_superclass."
        )
    )

    parser.add_argument(
        "--feature-weighting",
        choices=["none", "sqrt", "linear"],
        default="none",
        help=(
            "Optional weighting of TM-score feature columns by "
            "group size. 'sqrt' applies 1/sqrt(n), 'linear' "
            "applies 1/n, and 'none' leaves the matrix unchanged. "
            "Default: none."
        )
    )

    parser.add_argument(
        "--weight-group",
        choices=[
            "mapped_class",
            "mapped_superclass",
            "classification"
        ],
        default="mapped_class",
        help=(
            "Metadata column used to count group members for "
            "feature weighting. Default: mapped_class."
        )
    )

    parser.add_argument(
        "--method",
        choices=["pca", "umap", "mds", "both", "all"],
        default="both",
        help=(
            "Dimensionality-reduction method. 'both' runs PCA and UMAP; "
            "'all' runs PCA, classical MDS, and UMAP. Default: both."
        )
    )

    parser.add_argument(
        "--pca-components",
        type=int,
        default=2,
        help=(
            "Number of PCA components. Default: 2."
        )
    )

    parser.add_argument(
        "--mds-components",
        type=int,
        default=2,
        help=(
            "Number of classical MDS/PCoA dimensions. Default: 2."
        )
    )

    parser.add_argument(
        "--umap-input",
        choices=["precomputed", "features"],
        default="precomputed",
        help=(
            "UMAP input representation. 'precomputed' runs UMAP "
            "directly on distance = 1 - TM-score; 'features' runs "
            "UMAP on TM-score profile vectors. Default: precomputed."
        )
    )

    parser.add_argument(
        "--umap-neighbors",
        type=int,
        default=15,
        help=(
            "Number of UMAP neighbors. Default: 15."
        )
    )

    parser.add_argument(
        "--umap-min-dist",
        type=float,
        default=0.1,
        help=(
            "UMAP minimum distance. Default: 0.1."
        )
    )

    parser.add_argument(
        "--random-state",
        type=int,
        default=42,
        help=(
            "Random seed used by UMAP. Default: 42."
        )
    )

    args = parser.parse_args()

    os.makedirs(
        args.output_dir,
        exist_ok=True
    )

    print("======================================")
    print("Building TM-score matrix")
    print("======================================")

    full_matrix = build_tmscore_matrix(
        args.tmscore_csv
    )

    print(
        f"Full matrix: "
        f"{full_matrix.shape[0]} x "
        f"{full_matrix.shape[1]}"
    )

    metadata = build_metadata(
        pdb_annotation=args.pdb_annotation
    )

    if metadata is not None:
        selected_ids = (
            metadata["id"]
            .tolist()
        )

        found_ids = [
            structure_id
            for structure_id in selected_ids
            if structure_id in full_matrix.index
        ]

        missing_ids = [
            structure_id
            for structure_id in selected_ids
            if structure_id not in full_matrix.index
        ]

        matrix_without_annotation = [
            structure_id
            for structure_id in full_matrix.index
            if structure_id not in set(selected_ids)
        ]

        print(
            f"Annotation PDB-chain IDs: "
            f"{len(selected_ids)}"
        )

        print(
            f"Matched PDB-chain IDs: "
            f"{len(found_ids)}"
        )

        print(
            f"Missing annotation IDs: "
            f"{len(missing_ids)}"
        )

        print(
            f"Matrix IDs without annotation: "
            f"{len(matrix_without_annotation)}"
        )

        if missing_ids:
            missing_file = os.path.join(
                args.output_dir,
                "missing_annotation_ids.txt"
            )

            pd.Series(
                missing_ids,
                dtype=str
            ).to_csv(
                missing_file,
                index=False,
                header=False
            )

            print(
                f"[!] Saved missing annotation IDs to: "
                f"{missing_file}"
            )

        if matrix_without_annotation:
            unannotated_file = os.path.join(
                args.output_dir,
                "matrix_ids_without_annotation.txt"
            )

            pd.Series(
                matrix_without_annotation,
                dtype=str
            ).to_csv(
                unannotated_file,
                index=False,
                header=False
            )

            print(
                f"[!] Saved matrix IDs without annotation to: "
                f"{unannotated_file}"
            )

        if len(found_ids) < 2:
            raise ValueError(
                "Fewer than two annotated PDB-chain IDs "
                "were found in the TM-score matrix."
            )

        # Annotation determines both rows and features.
        feature_matrix = full_matrix.loc[
            found_ids,
            found_ids
        ]

        metadata = metadata[
            metadata["id"].isin(found_ids)
        ].copy()

        metadata = (
            metadata
            .set_index("id")
            .loc[found_ids]
            .reset_index()
        )

        print(
            f"Selected matrix: "
            f"{feature_matrix.shape[0]} x "
            f"{feature_matrix.shape[1]}"
        )

    else:
        feature_matrix = full_matrix.copy()

        split_ids = (
            feature_matrix.index
            .to_series()
            .str.rsplit("_", n=1, expand=True)
        )

        metadata = pd.DataFrame({
            "id": feature_matrix.index,
            "source": "pdb",
            "pdb_id": split_ids[0].values,
            "new_chain": split_ids[1].values,
            "original_chain": np.nan,
            "uniprot_id": np.nan,
            "organism": np.nan,
            "classification": np.nan,
            "gene_name": np.nan,
            "mapped_class": np.nan,
            "mapped_superclass": np.nan
        })

        print(
            "No annotation file provided. "
            "Using all PDB-chain structures."
        )

    # --------------------------------------------------------
    # Optional feature weighting
    # --------------------------------------------------------
    raw_feature_matrix = feature_matrix.copy()

    if args.feature_weighting != "none":
        if args.pdb_annotation is None:
            raise ValueError(
                "Feature weighting requires --pdb-annotation because "
                "group membership must be read from metadata."
            )

        print("======================================")
        print("Weighting TM-score feature columns")
        print("======================================")
        print(f"Weighting method: {args.feature_weighting}")
        print(f"Grouping column: {args.weight_group}")

        (
            feature_matrix,
            weight_summary,
            column_weight_info
        ) = weight_feature_columns(
            raw_feature_matrix,
            metadata,
            group_column=args.weight_group,
            method=args.feature_weighting
        )

        weights_file = os.path.join(
            args.output_dir,
            f"{args.weight_group}_weights_{args.feature_weighting}.csv"
        )

        column_weights_file = os.path.join(
            args.output_dir,
            f"feature_column_weights_{args.feature_weighting}.csv"
        )

        weight_summary.to_csv(
            weights_file,
            index=False
        )

        column_weight_info.to_csv(
            column_weights_file,
            index=False
        )

        print(
            f"[✓] Saved group counts and weights: "
            f"{weights_file}"
        )

        print(
            f"[✓] Saved per-column weights: "
            f"{column_weights_file}"
        )

    # --------------------------------------------------------
    # Save feature matrices and metadata
    # --------------------------------------------------------
    raw_matrix_file = os.path.join(
        args.output_dir,
        "tmscore_feature_matrix_unweighted.csv"
    )

    metadata_file = os.path.join(
        args.output_dir,
        "metadata.csv"
    )

    raw_feature_matrix.to_csv(
        raw_matrix_file
    )

    if args.feature_weighting == "none":
        analysis_matrix_file = os.path.join(
            args.output_dir,
            "tmscore_feature_matrix.csv"
        )
    else:
        analysis_matrix_file = os.path.join(
            args.output_dir,
            f"tmscore_feature_matrix_weighted_{args.feature_weighting}.csv"
        )

    feature_matrix.to_csv(
        analysis_matrix_file
    )

    metadata.to_csv(
        metadata_file,
        index=False
    )

    print(
        f"[✓] Saved unweighted feature matrix: "
        f"{raw_matrix_file}"
    )

    print(
        f"[✓] Saved analysis feature matrix: "
        f"{analysis_matrix_file}"
    )

    print(
        f"[✓] Saved metadata: "
        f"{metadata_file}"
    )

    # --------------------------------------------------------
    # PCA
    # --------------------------------------------------------
    if args.method in ["pca", "both", "all"]:
        print("Running PCA...")

        pca_df = run_pca(
            feature_matrix,
            n_components=args.pca_components
        )

        pca_df = pca_df.merge(
            metadata,
            on="id",
            how="left"
        )

        pca_suffix = (
            "unweighted"
            if args.feature_weighting == "none"
            else f"weighted_{args.feature_weighting}"
        )

        pca_file = os.path.join(
            args.output_dir,
            f"pca_coordinates_{pca_suffix}.csv"
        )

        pca_df.to_csv(
            pca_file,
            index=False
        )

        print(
            f"[✓] Saved PCA coordinates: "
            f"{pca_file}"
        )

    # --------------------------------------------------------
    # Classical MDS / PCoA
    # --------------------------------------------------------
    if args.method in ["mds", "all"]:
        print("Running classical MDS (PCoA) on 1 - TM-score...")

        # Classical MDS uses the original pairwise TM-score matrix.
        # Feature-column weighting is intentionally not applied here.
        distance_matrix = build_tmscore_distance_matrix(
            raw_feature_matrix
        )

        distance_file = os.path.join(
            args.output_dir,
            "tmscore_distance_matrix_1_minus_tm.csv"
        )

        distance_matrix.to_csv(
            distance_file
        )

        (
            mds_df,
            mds_eigenvalues_df,
            mds_summary
        ) = run_classical_mds(
            distance_matrix,
            n_components=args.mds_components
        )

        mds_df = mds_df.merge(
            metadata,
            on="id",
            how="left"
        )

        mds_file = os.path.join(
            args.output_dir,
            "mds_coordinates_classical.csv"
        )

        mds_eigenvalues_file = os.path.join(
            args.output_dir,
            "mds_eigenvalues_classical.csv"
        )

        mds_summary_file = os.path.join(
            args.output_dir,
            "mds_summary_classical.csv"
        )

        mds_df.to_csv(
            mds_file,
            index=False
        )

        mds_eigenvalues_df.to_csv(
            mds_eigenvalues_file,
            index=False
        )

        pd.DataFrame(
            [mds_summary]
        ).to_csv(
            mds_summary_file,
            index=False
        )

        print(
            f"[✓] Saved TM-score distance matrix: "
            f"{distance_file}"
        )

        print(
            f"[✓] Saved classical MDS coordinates: "
            f"{mds_file}"
        )

        print(
            f"[✓] Saved classical MDS eigenvalues: "
            f"{mds_eigenvalues_file}"
        )

        print(
            f"[✓] Saved classical MDS summary: "
            f"{mds_summary_file}"
        )

        print(
            "Classical MDS diagnostics: "
            f"selected dimensions explain "
            f"{mds_summary['fraction_positive_explained_by_selected_dimensions']:.4f} "
            "of the positive eigenvalue sum; "
            f"negative/positive eigenvalue ratio = "
            f"{mds_summary['negative_to_positive_eigenvalue_ratio']:.4f}."
        )

    # --------------------------------------------------------
    # UMAP
    # --------------------------------------------------------
    if args.method in ["umap", "both", "all"]:
        print("Running UMAP...")

        if args.umap_input == "precomputed":
            print("UMAP input: precomputed distance = 1 - TM-score")

            umap_distance_matrix = build_tmscore_distance_matrix(
                raw_feature_matrix
            )

            umap_distance_file = os.path.join(
                args.output_dir,
                "tmscore_distance_matrix_1_minus_tm.csv"
            )

            if not os.path.exists(umap_distance_file):
                umap_distance_matrix.to_csv(umap_distance_file)
                print(
                    f"[✓] Saved TM-score distance matrix: "
                    f"{umap_distance_file}"
                )

            umap_df = run_umap_precomputed(
                umap_distance_matrix,
                n_neighbors=args.umap_neighbors,
                min_dist=args.umap_min_dist,
                random_state=args.random_state
            )

            umap_suffix = "precomputed_1_minus_tm"

        else:
            print("UMAP input: TM-score profile vectors")

            umap_df = run_umap_features(
                feature_matrix,
                n_neighbors=args.umap_neighbors,
                min_dist=args.umap_min_dist,
                random_state=args.random_state
            )

            umap_suffix = (
                "features_unweighted"
                if args.feature_weighting == "none"
                else f"features_weighted_{args.feature_weighting}"
            )

        umap_df = umap_df.merge(
            metadata,
            on="id",
            how="left"
        )

        umap_file = os.path.join(
            args.output_dir,
            f"umap_coordinates_{umap_suffix}.csv"
        )

        umap_df.to_csv(
            umap_file,
            index=False
        )

        print(
            f"[✓] Saved UMAP coordinates: "
            f"{umap_file}"
        )

    print("======================================")
    print("[✓] Finished.")
    print("======================================")


if __name__ == "__main__":
    main()
