import argparse
import os
from pathlib import Path
from typing import Dict, List
from collections import defaultdict
import re
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt



SPECIES_CODE_TO_NAME = {
    "PIN": "P_incompleta",
    "PLA": "P_lancifolia",
    "PPO": "P_polyphylla",
    "PQU": "P_quadrifolia",
    "P_t": "P_thibetica",
    "P_r": "Pseudotrillium_rivale",
    "TCE": "T_cernum",
    "TER": "T_erectum",
    "TFL": "T_flexipes",
    "T_o": "T_ovatum",
    "T_r": "T_rivale",
    "T_u": "T_undulatum",
    "Tx2": "Txerophyllum_tenax",
}


def extract_individual(sample_name: str) -> str:
    """Return the individual code as first 3 characters of a sequence name."""
    if not isinstance(sample_name, str) or len(sample_name) < 3:
        return "UNK"
    return sample_name[:3]


def compute_stats(values: pd.Series) -> Dict[str, float]:
    """Compute heterogeneity stats for a numeric series."""
    v = pd.to_numeric(values, errors="coerce").dropna()
    if v.empty:
        return {
            "count": 0,
            "mean": np.nan,
            "median": np.nan,
            "std": np.nan,
            "min": np.nan,
            "max": np.nan,
            "p25": np.nan,
            "p75": np.nan,
            "iqr": np.nan,
            "cv": np.nan,
        }
    p25 = float(v.quantile(0.25))
    p75 = float(v.quantile(0.75))
    mean = float(v.mean())
    std = float(v.std(ddof=1))
    return {
        "count": int(v.count()),
        "mean": mean,
        "median": float(v.median()),
        "std": std,
        "min": float(v.min()),
        "max": float(v.max()),
        "p25": p25,
        "p75": p75,
        "iqr": p75 - p25,
        "cv": (std / mean) if mean != 0 else np.nan,
    }


def normalize_species_label(individual_code: str) -> str:
    """Map the compact individual code to the species label used in the analysis tables."""
    return SPECIES_CODE_TO_NAME.get(individual_code, individual_code)


def classify_element_type(final_annotation: str) -> str:
    """Collapse cluster annotations into the broad repetitive-element classes used in the summary tables."""
    ann = str(final_annotation).lower()
    if "satellite" in ann:
        return "Satellite"
    if "ty3_gypsy" in ann or "ty3/gypsy" in ann or "gypsy" in ann:
        return "Ty3/Gypsy"
    if "ty1_copia" in ann or "ty1/copia" in ann or "copia" in ann:
        return "Ty1/Copia"
    if "pararetrovirus" in ann:
        return "Pararetrovirus"
    if "transpos" in ann and "retro" not in ann:
        return "DNA transposons"
    if "line" in ann:
        return "LINE"
    if "rdna" in ann:
        return "rDNA"
    if "plastid" in ann:
        return "Plastid"
    if "mito" in ann or "mitochond" in ann:
        return "mito"
    if "ltr" in ann:
        return "LTR"
    if "all" in ann or "other" in ann or not ann.strip():
        return "Unclassified"
    return "Other"


def load_cluster_annotations(cluster_table_path: Path) -> pd.DataFrame:
    """Load cluster annotations and attach a normalized cluster id plus broad element class."""
    if not cluster_table_path.exists():
        raise FileNotFoundError(f"Cluster table not found: {cluster_table_path}")

    header_row = 0
    with cluster_table_path.open("r", encoding="utf-8-sig") as handle:
        for line_number, line in enumerate(handle):
            stripped = line.lstrip()
            if stripped.startswith('"Cluster"') or stripped.startswith("Cluster"):
                header_row = line_number
                break
    
    cluster_table = pd.read_csv(cluster_table_path, skiprows=header_row)

    cluster_columns = {col.lower(): col for col in cluster_table.columns}
    if "cluster" not in cluster_columns:
        raise ValueError(f"No cluster column found in {cluster_table_path}")

    cluster_col = cluster_columns["cluster"]
    auto_col = cluster_columns.get("automatic_annotation", "")
    tarean_col = cluster_columns.get("tarean_annotation", "")
    final_col = cluster_columns.get("final_annotation", "")

    cluster_table = cluster_table.copy()
    cluster_table["cluster_num"] = pd.to_numeric(cluster_table[cluster_col], errors="coerce")
    cluster_table = cluster_table.dropna(subset=["cluster_num"])
    cluster_table["cluster_num"] = cluster_table["cluster_num"].astype(int)
    cluster_table["cluster"] = cluster_table["cluster_num"].map(lambda value: f"CL{value:04d}")
    cluster_table["element_type"] = cluster_table.apply(
        lambda row: classify_element_type(
            row[final_col] if final_col else "",
        ),
        axis=1,
    )
    return cluster_table[["cluster", "element_type"]]


def process_cluster(cluster_dir: Path, output_dir: Path, bins: int = 50, min_count: int = 5) -> List[Dict[str, object]]:
    """
    Process a single cluster directory: read hitsort_part.csv, filter same-individual hits
    (excluding exact 100% matches), generate per-individual histograms and stats, and return stats rows.
    """
    hitsort_path = cluster_dir / "hitsort_part.csv"
    if not hitsort_path.exists():
        return []

    try:
        df = pd.read_csv(hitsort_path, header=None, sep="\t")
    except Exception as e:
        print(f"Failed reading {hitsort_path}: {e}")
        return []

    # Expect columns: 0=qname, 1=sname, 9=value (e.g., percent identity)
    if df.shape[1] < 12:
        print(f"Unexpected format in {hitsort_path} (columns={df.shape[1]}), skipping.")
        return []

    df["ind1"] = df.iloc[:, 0].astype(str).str.slice(0, 3)
    df["ind2"] = df.iloc[:, 1].astype(str).str.slice(0, 3)
    df["value"] = pd.to_numeric(df.iloc[:, 9], errors="coerce")

    # Keep only same-individual hits and exclude exact 100% identity
    same_ind = df[(df["ind1"] == df["ind2"]) & (df["value"] != 100)].copy()
    if same_ind.empty:
        return []

    cluster_id = cluster_dir.name.replace("dir_", "")
    cluster_out = output_dir / cluster_id
    cluster_out.mkdir(parents=True, exist_ok=True)

    stats_rows: List[Dict[str, object]] = []
    for ind_code, sub in same_ind.groupby("ind1"):
        values = sub["value"]  # numeric value column (e.g., percent identity)
        stats = compute_stats(values)

        # Only plot if we have enough data points
        if stats["count"] >= min_count:
            plt.figure(figsize=(6, 4))
            plt.hist(values.dropna(), bins=bins, edgecolor="black", color="green")
            plt.xlabel("Value (col 10 of hitsort)")
            plt.ylabel("Frequency")
            plt.title(f"{cluster_id} - {ind_code} (n={stats['count']})")
            out_png = cluster_out / f"{cluster_id}_{ind_code}.png"
            plt.tight_layout()
            plt.savefig(out_png)
            plt.close()

        stats_row = {"cluster": cluster_id, "individual": ind_code}
        stats_row.update(stats)
        stats_rows.append(stats_row)

    # Also write per-cluster stats CSV
    if stats_rows:
        per_cluster_csv = cluster_out / f"{cluster_id}_stats.csv"
        pd.DataFrame(stats_rows).to_csv(per_cluster_csv, index=False)

    return stats_rows


def aggregate_individuals(cluster_dirs: List[Path], output_dir: Path, bins: int = 50, min_count: int = 5,
                          exclude_str_ids: set | None = None, exclude_num_ids: set | None = None) -> List[Dict[str, object]]:
    """
    Aggregate same-individual hits across all provided clusters (excluding exact 100% matches),
    generate one pooled histogram per individual, and return aggregated stats rows.
    In addition to pooled stats from all hits, this computes per-individual:
    - unweighted mean of per-cluster means
    - weighted mean of per-cluster means (weights = per-cluster counts)
    Outputs are written under output_dir/aggregate.
    """
    agg_values = defaultdict(list)  # individual -> list of numeric values (pooled)
    cluster_means = defaultdict(list)  # individual -> list of per-cluster means
    cluster_counts = defaultdict(list)  # individual -> list of per-cluster counts

    for cluster_dir in cluster_dirs:
        # Exclude requested clusters
        cluster_id_str = cluster_dir.name.replace("dir_", "")
        m = re.search(r"(\d+)$", cluster_id_str)
        cluster_id_num = int(m.group(1)) if m else None
        if exclude_str_ids and cluster_id_str in exclude_str_ids:
            continue
        if exclude_num_ids and (cluster_id_num is not None) and (cluster_id_num in exclude_num_ids):
            continue
        hitsort_path = cluster_dir / "hitsort_part.csv"
        if not hitsort_path.exists():
            continue
        try:
            df = pd.read_csv(hitsort_path, header=None, sep="\t")
        except Exception:
            continue
        if df.shape[1] < 12:
            continue

        df["ind1"] = df.iloc[:, 0].astype(str).str.slice(0, 3)
        df["ind2"] = df.iloc[:, 1].astype(str).str.slice(0, 3)
        df["value"] = pd.to_numeric(df.iloc[:, 9], errors="coerce")

        same_ind = df[(df["ind1"] == df["ind2"]) & (df["value"] != 100)].copy()
        if same_ind.empty:
            continue

        for ind_code, sub in same_ind.groupby("ind1"):
            s = sub["value"].dropna()
            if not s.empty:
                agg_values[ind_code].extend(s.tolist())
                cluster_means[ind_code].append(float(s.mean()))
                cluster_counts[ind_code].append(int(s.count()))

    agg_out = output_dir / "aggregate"
    agg_out.mkdir(parents=True, exist_ok=True)

    stats_rows: List[Dict[str, object]] = []
    for ind_code, vals in agg_values.items():
        series = pd.Series(vals)
        stats = compute_stats(series)

        if stats["count"] >= min_count:
            plt.figure(figsize=(6, 4))
            plt.hist(series.dropna(), bins=bins, edgecolor="black", color="blue")
            plt.xlabel("Value (col 10 of hitsort)")
            plt.ylabel("Frequency")
            plt.title(f"Aggregate - {ind_code} (n={stats['count']})")
            out_png = agg_out / f"aggregate_{ind_code}.png"
            plt.tight_layout()
            plt.savefig(out_png)
            plt.close()

        # Compute per-cluster mean aggregations
        if cluster_means[ind_code]:
            unweighted_mean = float(np.mean(cluster_means[ind_code]))
            if sum(cluster_counts[ind_code]) > 0:
                weighted_mean = float(np.average(cluster_means[ind_code], weights=cluster_counts[ind_code]))
            else:
                weighted_mean = np.nan
            per_cluster_n = len(cluster_means[ind_code])
            total_count = sum(cluster_counts[ind_code])
        else:
            unweighted_mean = np.nan
            weighted_mean = np.nan
            per_cluster_n = 0
            total_count = 0

        stats_row = {"individual": ind_code,
                     "aggregate_unweighted_mean_of_cluster_means": unweighted_mean,
                     "aggregate_weighted_mean_of_cluster_means": weighted_mean,
                     "clusters_with_data": per_cluster_n,
                     "total_hits": total_count}
        stats_row.update(stats)
        stats_rows.append(stats_row)

    if stats_rows:
        per_csv = agg_out / "aggregate_stats.csv"
        pd.DataFrame(stats_rows).to_csv(per_csv, index=False)

    return stats_rows


def find_cluster_dirs(clusters_root: Path) -> List[Path]:
    """Return all directories under clusters_root that look like dir_CLxxxx and contain hitsort_part.csv."""
    if not clusters_root.exists():
        raise FileNotFoundError(f"Clusters root not found: {clusters_root}")
    dirs = []
    for child in clusters_root.iterdir():
        if child.is_dir() and child.name.startswith("dir_CL") and (child / "hitsort_part.csv").exists():
            dirs.append(child)
    return sorted(dirs)


def summarize_from_stats(output_root: Path, metric: str = "mean", weight_col: str = "count") -> None:
    """
    Read stats_summary.csv and compute:
    - Weighted mean of the selected metric per individual (weights = count)
    - Weighted mean of the selected metric per cluster (across individuals in that cluster)
    Writes two CSVs under output_root.
    """
    summary_csv = output_root / "stats_summary.csv"
    if not summary_csv.exists():
        print(f"stats_summary.csv not found at {summary_csv}; cannot summarize.")
        return

    try:
        df = pd.read_csv(summary_csv)
    except Exception as e:
        print(f"Failed reading {summary_csv}: {e}")
        return

    required_cols = {"cluster", "individual", metric, weight_col}
    missing = required_cols - set(df.columns)
    if missing:
        print(f"Missing columns in stats_summary.csv: {', '.join(sorted(missing))}")
        return

    # Clean rows: numeric metric & weights > 0
    df[metric] = pd.to_numeric(df[metric], errors="coerce")
    df[weight_col] = pd.to_numeric(df[weight_col], errors="coerce")
    df = df.dropna(subset=[metric, weight_col])
    df = df[df[weight_col] > 0]
    if df.empty:
        print("No valid rows in stats_summary for summarization.")
        return

    # Weighted mean per individual
    def wmean(g: pd.DataFrame) -> float:
        return float(np.average(g[metric], weights=g[weight_col])) if g[weight_col].sum() > 0 else np.nan

    ind_summary = (
        df.groupby("individual")
        .apply(wmean)
        .reset_index(name=f"weighted_mean_{metric}")
    )

    # Weighted mean per cluster (across individuals in that cluster)
    cl_summary = (
        df.groupby("cluster")
        .apply(wmean)
        .reset_index(name=f"weighted_mean_{metric}")
    )

    ind_out = output_root / "mean_heterogeneity_per_individual.csv"
    cl_out = output_root / "mean_cluster_heterogeneity.csv"
    ind_summary.to_csv(ind_out, index=False)
    cl_summary.to_csv(cl_out, index=False)
    print(f"Wrote per-individual weighted means: {ind_out}")
    print(f"Wrote per-cluster weighted means: {cl_out}")


def summarize_by_element_type(output_root: Path, cluster_table_path: Path) -> None:
    """
    Summarize weighted identity mean and pooled sd for each species and repetitive-element class.
    The calculation uses per-cluster means, standard deviations, and counts from stats_summary.csv.
    """
    summary_csv = output_root / "stats_summary.csv"
    if not summary_csv.exists():
        print(f"stats_summary.csv not found at {summary_csv}; cannot summarize by element type.")
        return

    try:
        df = pd.read_csv(summary_csv)
    except Exception as e:
        print(f"Failed reading {summary_csv}: {e}")
        return

    required_cols = {"cluster", "individual", "count", "mean", "std"}
    missing = required_cols - set(df.columns)
    if missing:
        print(f"Missing columns in stats_summary.csv: {', '.join(sorted(missing))}")
        return

    try:
        annotations = load_cluster_annotations(cluster_table_path)
    except Exception as e:
        print(f"Failed reading cluster annotations from {cluster_table_path}: {e}")
        return

    df = df.merge(annotations, on="cluster", how="left")
    df["element_type"] = df["element_type"].fillna("Unknown")
    df["species"] = df["individual"].astype(str).map(normalize_species_label)

    for col in ["count", "mean", "std"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["count", "mean"])
    df = df[df["count"] > 0]
    if df.empty:
        print("No valid rows in stats_summary for element-type summarization.")
        return

    rows: List[Dict[str, object]] = []
    for (species, element_type), group in df.groupby(["species", "element_type"], dropna=False):
        total_count = int(group["count"].sum())
        if total_count <= 0:
            continue

        weighted_mean = float(np.average(group["mean"], weights=group["count"]))

        if total_count > 1:
            within_ss = ((group["count"] - 1) * (group["std"] ** 2)).fillna(0.0)
            between_ss = group["count"] * (group["mean"] - weighted_mean) ** 2
            pooled_var = float((within_ss.sum() + between_ss.sum()) / (total_count - 1))
            pooled_sd = float(np.sqrt(pooled_var)) if pooled_var >= 0 else np.nan
        else:
            pooled_sd = np.nan

        rows.append(
            {
                "species": species,
                "element_type": element_type,
                "weighted_identity_mean": weighted_mean,
                "weighted_identity_sd": pooled_sd,
                "clusters_with_data": int(group.shape[0]),
                "total_hits": total_count,
            }
        )

    if not rows:
        print("No element-type summaries produced.")
        return

    out_csv = output_root / "weighted_identity_by_species_and_element_type.csv"
    result = pd.DataFrame(rows).sort_values(["species", "element_type"])
    result.to_csv(out_csv, index=False)
    print(f"Wrote species-by-element summary: {out_csv}")

    wide = result.pivot(index="species", columns="element_type")
    wide.columns = [f"{element_type}_{stat}" for stat, element_type in wide.columns]
    wide = wide.reset_index().sort_values("species")
    wide_out_csv = output_root / "weighted_identity_by_species_and_element_type_wide.csv"
    wide.to_csv(wide_out_csv, index=False)
    print(f"Wrote wide species-by-element summary: {wide_out_csv}")

def create_selected_clusters_pdf(
    cluster_dirs: List[Path],
    output_root: Path,
    selected_clusters: List[int],
    bins: int = 50,
    min_count: int = 5,
) -> None:
    """
    Create one multi-page PDF containing all individual histograms
    from the selected clusters.

    Each page represents one cluster-individual combination.
    Only same-individual hits are retained, and exact 100% identity
    matches are excluded.
    """
    selected_set = set(selected_clusters)

    selected_dirs = []

    for cluster_dir in cluster_dirs:
        cluster_id = cluster_dir.name.replace("dir_", "")

        match = re.search(r"(\d+)$", cluster_id)
        cluster_number = int(match.group(1)) if match else None

        if cluster_number in selected_set:
            selected_dirs.append(cluster_dir)

    if not selected_dirs:
        print(
            "No matching cluster directories found for: "
            + ", ".join(map(str, selected_clusters))
        )
        return

    output_pdf = output_root / "clusters_3_and_4_histograms.pdf"

    plots_written = 0

    with PdfPages(output_pdf) as pdf:

        for cluster_dir in selected_dirs:

            cluster_id = cluster_dir.name.replace("dir_", "")
            hitsort_path = cluster_dir / "hitsort_part.csv"

            if not hitsort_path.exists():
                print(f"Missing file: {hitsort_path}")
                continue

            try:
                df = pd.read_csv(
                    hitsort_path,
                    header=None,
                    sep="\t"
                )
            except Exception as error:
                print(f"Failed reading {hitsort_path}: {error}")
                continue

            if df.shape[1] < 12:
                print(
                    f"Unexpected format in {hitsort_path}: "
                    f"{df.shape[1]} columns"
                )
                continue

            df["ind1"] = (
                df.iloc[:, 0]
                .astype(str)
                .str.slice(0, 3)
            )

            df["ind2"] = (
                df.iloc[:, 1]
                .astype(str)
                .str.slice(0, 3)
            )

            df["value"] = pd.to_numeric(
                df.iloc[:, 9],
                errors="coerce"
            )

            same_individual = df[
                (df["ind1"] == df["ind2"]) &
                (df["value"] != 100) &
                (df["value"].notna())
            ].copy()

            if same_individual.empty:
                print(f"No valid same-individual hits for {cluster_id}")
                continue

            for individual_code, subset in same_individual.groupby("ind1"):

                values = subset["value"].dropna()

                if len(values) < min_count:
                    continue

                species_name = normalize_species_label(individual_code)
                stats = compute_stats(values)

                fig, ax = plt.subplots(figsize=(7, 5))

                ax.hist(
                    values,
                    bins=bins,
                    edgecolor="black",
                    linewidth=0.6,
                    color="#3B82B4",
                    alpha=0.85
                )

                ax.axvline(
                    stats["mean"],
                    color="#D62728",
                    linestyle="--",
                    linewidth=1.2,
                    label=f"Mean = {stats['mean']:.2f}"
                )

                ax.axvline(
                    stats["median"],
                    color="#FF7F0E",
                    linestyle=":",
                    linewidth=1.2,
                    label=f"Median = {stats['median']:.2f}"
                )

                ax.set_xlabel("Sequence identity (%)")
                ax.set_ylabel("Frequency")

                readable_species_name = species_name.replace("_", " ")

                ax.set_title(
                    f"{cluster_id} | {readable_species_name}\n"
                    f"n = {stats['count']}, SD = {stats['std']:.2f}"
                )

                ax.legend(
                    frameon=False,
                    fontsize=9
                )

                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)

                fig.tight_layout()

                pdf.savefig(
                    fig,
                    bbox_inches="tight"
                )

                plt.close(fig)
                plots_written += 1

    if plots_written > 0:
        print(
            f"Wrote {plots_written} plots to PDF: "
            f"{output_pdf}"
        )
    else:
        if output_pdf.exists():
            output_pdf.unlink()

        print(
            "No plots were written. Check the selected cluster IDs "
            "and the minimum-count threshold."
        )

def main():
    parser = argparse.ArgumentParser(description="Per-cluster, per-individual histograms and heterogeneity stats from RepeatExplorer hitsort files.")
    parser.add_argument(
        "--clusters-root",
        required=True,
        help="Path to the clusters root directory containing dir_CLxxxx folders",
    )
    parser.add_argument(
        "--output-root",
        required=False,
        help="Directory to write outputs (default: clusters-root/..../analysis_output)",
    )
    parser.add_argument("--bins", type=int, default=50, help="Histogram bin count (default: 50)")
    parser.add_argument("--min-count", type=int, default=5, help="Minimum hits to plot a histogram (default: 5)")
    parser.add_argument("--aggregate-per-individual", action="store_true", help="Also produce aggregated per-individual histograms and stats across all clusters")
    parser.add_argument("--only-aggregate", action="store_true", help="Produce only aggregated per-individual outputs; skip per-cluster processing")
    parser.add_argument("--summarize-from-stats", action="store_true", help="Compute weighted mean heterogeneity per individual and per cluster from stats_summary.csv")
    parser.add_argument("--summarize-by-element-type", action="store_true", help="Compute weighted identity mean and sd per species and repetitive-element type from stats_summary.csv")
    parser.add_argument("--cluster-table", type=str, default="", help="Path to CLUSTER_TABLE.csv used to assign repetitive-element types")
    parser.add_argument("--exclude-clusters", type=str, default="", help="Comma-separated clusters to exclude from aggregation/summaries (e.g., 156,157 or CL156,CL157)")
    parser.add_argument("--limit-clusters", type=int, default=None, help="Limit aggregated outputs to the first N clusters (sorted by name)")

    args = parser.parse_args()
    clusters_root = Path(args.clusters_root)

    if args.output_root:
        output_root = Path(args.output_root)
    else:
        output_root = clusters_root.parent / "analysis_output"
    output_root.mkdir(parents=True, exist_ok=True)

    # Handle summarize-by-element-type early since it doesn't need cluster_dirs
    if args.summarize_by_element_type:
        if args.cluster_table:
            cluster_table_path = Path(args.cluster_table)
        else:
            cluster_table_path = clusters_root.parent / "RE2_results" / "compaqrative" / "CLUSTER_TABLE.csv"
        summarize_by_element_type(output_root, cluster_table_path)
        return
    
    cluster_dirs = find_cluster_dirs(clusters_root)
    if not cluster_dirs:
        print(f"No cluster directories found under {clusters_root}")
        return
    create_selected_clusters_pdf(
        cluster_dirs=cluster_dirs,
        output_root=output_root,
        selected_clusters=[3, 4],
        bins=args.bins,
        min_count=args.min_count,
    )
    # Parse excluded clusters into string IDs and numeric IDs
    def parse_excluded_clusters(spec: str) -> tuple[set, set]:
        str_ids: set = set()
        num_ids: set = set()
        if not spec:
            return str_ids, num_ids
        parts = [p.strip() for p in spec.split(",") if p.strip()]
        for p in parts:
            str_ids.add(p)
            m = re.search(r"(\d+)$", p)
            if m:
                try:
                    num_ids.add(int(m.group(1)))
                except ValueError:
                    pass
        return str_ids, num_ids

    excluded_str_ids, excluded_num_ids = parse_excluded_clusters(args.exclude_clusters)

    if not args.only_aggregate:
        all_stats: List[Dict[str, object]] = []
        for cdir in cluster_dirs:
            rows = process_cluster(cdir, output_root, bins=args.bins, min_count=args.min_count)
            all_stats.extend(rows)

        if all_stats:
            summary_csv = output_root / "stats_summary.csv"
            pd.DataFrame(all_stats).to_csv(summary_csv, index=False)
            print(f"Wrote summary stats: {summary_csv}")
        else:
            print("No stats produced (no same-individual hits found or files missing).")
    else:
        print("Skipping per-cluster processing; generating aggregated outputs only.")

    # Optional aggregated per-individual outputs across all clusters
    if args.only_aggregate or args.aggregate_per_individual:
        # Limit aggregation to first N clusters if requested
        agg_cluster_dirs = cluster_dirs
        if args.limit_clusters is not None and args.limit_clusters > 0:
            agg_cluster_dirs = cluster_dirs[:args.limit_clusters]

        agg_stats = aggregate_individuals(
            agg_cluster_dirs,
            output_root,
            bins=args.bins,
            min_count=args.min_count,
            exclude_str_ids=excluded_str_ids,
            exclude_num_ids=excluded_num_ids,
        )
        if agg_stats:
            print(f"Wrote aggregated outputs under {output_root / 'aggregate'}")
        else:
            print("No aggregated stats produced (no same-individual hits found).")

    # Summaries computed from stats_summary.csv
    if args.summarize_from_stats:
        # Filter out excluded clusters before summarizing
        summary_csv = output_root / "stats_summary.csv"
        if summary_csv.exists():
            try:
                df_sum = pd.read_csv(summary_csv)
                if excluded_str_ids or excluded_num_ids:
                    # Drop excluded clusters by string ID or numeric suffix
                    def is_excluded(cl: str) -> bool:
                        if excluded_str_ids and cl in excluded_str_ids:
                            return True
                        m2 = re.search(r"(\d+)$", str(cl))
                        if excluded_num_ids and m2:
                            try:
                                return int(m2.group(1)) in excluded_num_ids
                            except ValueError:
                                return False
                        return False
                    df_sum = df_sum[~df_sum["cluster"].apply(is_excluded)]
                    df_sum.to_csv(summary_csv, index=False)
            except Exception:
                pass
        summarize_from_stats(output_root, metric="mean", weight_col="count")



if __name__ == "__main__":
    main()