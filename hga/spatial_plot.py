"""Plot existing gsMap 1.x spatial-LDSC results without rerunning inference."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import Normalize
from matplotlib.figure import Figure

from .plots import FORMATS, plot_lock, save_formats

SCORES = {"p": "Spatial LDSC −log10(P)", "beta": "Spatial LDSC β", "z": "Spatial LDSC Z"}
ORIENTATIONS = ("data", "image", "flip-x", "flip-both")


def _table(path: Path, columns: list[str]) -> pd.DataFrame:
    name = path.name.lower()
    if name.endswith((".csv", ".csv.gz")):
        sep = ","
    elif name.endswith((".tsv", ".tsv.gz")):
        sep = "\t"
    else:
        raise ValueError(f"Expected .csv[.gz] or .tsv[.gz]: {path.name}")
    values = pd.read_csv(path, sep=sep, dtype={"spot": str}, keep_default_na=False)
    missing = set(columns).difference(values.columns)
    if missing:
        raise ValueError(f"{path.name} is missing required columns: {', '.join(sorted(missing))}")
    return values[columns].copy()


def _coords(path: Path) -> pd.DataFrame:
    if path.suffix.lower() != ".h5ad":
        return _table(path, ["spot", "x", "y"])
    try:
        import anndata
    except ImportError as error:
        raise ValueError("For H5AD coordinates, install anndata in the HGA Python environment "
                         "or provide a CSV/TSV with spot,x,y.") from error
    data = anndata.read_h5ad(path, backed="r")
    try:
        if "spatial" not in data.obsm:
            raise ValueError("H5AD must contain obsm['spatial'].")
        xy = np.asarray(data.obsm["spatial"])
        if xy.shape != (data.n_obs, 2):
            raise ValueError("H5AD obsm['spatial'] must contain exactly two coordinates per spot.")
        return pd.DataFrame({"spot": data.obs_names.astype(str), "x": xy[:, 0], "y": xy[:, 1]})
    finally:
        data.file.close()


def _validate(frame: pd.DataFrame, numeric: list[str], name: str) -> pd.DataFrame:
    if frame.empty:
        raise ValueError(f"No rows in {name}.")
    spots = frame["spot"]
    if spots.isna().any() or spots.astype(str).str.strip().eq("").any():
        raise ValueError(f"Empty spot IDs in {name}.")
    if spots.duplicated().any():
        raise ValueError(f"Duplicate spot IDs in {name}. Use one sample/result per plot.")
    for col in numeric:
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
        if not np.isfinite(frame[col].to_numpy(dtype=float)).all():
            raise ValueError(f"Non-finite or non-numeric {col} in {name}.")
    return frame


def plot_spatial(
    results: Path, coords: Path, out: Path, *, score: str = "p", orientation: str = "data",
    title: str = "gsMap spatial enrichment", allow_unmatched_results: bool = False,
) -> dict:
    """Export PDF/SVG/PNG and a spot-join summary. Coordinates are never inferred or changed."""
    if score not in SCORES or orientation not in ORIENTATIONS:
        raise ValueError("Unknown spatial score or orientation.")
    results, coords, out = map(Path, (results, coords, out))
    values = _validate(_table(results, ["spot", score]), [score], "spatial LDSC results")
    if score == "p" and not values["p"].between(0, 1, inclusive="right").all():
        raise ValueError("gsMap p-values must be in (0, 1]; upstream gsMap clips p at 1e-300.")
    locations = _validate(_coords(coords), ["x", "y"], "spatial coordinates")
    joined = locations.merge(values, on="spot", how="left", validate="one_to_one")
    has_score = joined[score].notna()
    scored = joined.loc[has_score].copy()
    unmatched = len(values) - len(scored)
    if not len(scored):
        raise ValueError("No shared spot IDs. Use the matching sample and exact upstream spot IDs.")
    if unmatched and not allow_unmatched_results:
        raise ValueError(f"{unmatched} result spot(s) lack coordinates; first verify sample and "
                         "spot IDs. Use --allow-unmatched-results only for an intentional subset.")

    if score == "p":
        scored["color"] = -np.log10(scored["p"])
        lim = float(scored["color"].max()) or 1.0
        norm, cmap = Normalize(0, lim), "viridis"
    else:
        scored["color"] = scored[score]
        lim = float(np.abs(scored["color"]).max()) or 1.0
        norm, cmap = Normalize(-lim, lim), "RdBu_r"
    order = scored["color"].abs().sort_values(kind="stable").index
    scored = scored.loc[order]
    summary = {
        "score": score, "orientation": orientation, "coordinate_spots": len(locations),
        "result_spots": len(values), "plotted_spots": len(scored),
        "coordinate_only_spots": int((~has_score).sum()), "result_only_spots": unmatched,
        "p_values": "one-sided nominal, not multiple-testing-adjusted" if score == "p" else None,
        "outputs": [f"spatial_enrichment.{ext}" for ext in FORMATS],
    }

    out.mkdir(parents=True, exist_ok=True)
    # Make the text and scores portable. Spatial points remain vector objects in PDF/SVG.
    with plot_lock:
        fig = Figure(figsize=(7.4, 6.4), layout="constrained")
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        size = min(40.0, max(0.65, 4e4 / len(joined)))
        if not has_score.all():
            bg = joined.loc[~has_score]
            ax.scatter(bg["x"], bg["y"], s=size, c="#d9d9d9", linewidths=0, label="No result")
            ax.legend(loc="best", frameon=False)
        im = ax.scatter(scored["x"], scored["y"], c=scored["color"], s=size,
                        norm=norm, cmap=cmap, linewidths=0)
        if orientation in ("flip-x", "flip-both"):
            ax.invert_xaxis()
        if orientation in ("image", "flip-both"):
            ax.invert_yaxis()
        ax.set_aspect("equal", adjustable="box")
        ax.set(xlabel="Spatial x", ylabel="Spatial y")
        ax.set_title(title, parse_math=False)
        cbar_label = SCORES[score]
        if score == "p":
            cbar_label += " (one-sided nominal)"
        fig.colorbar(im, ax=ax, label=cbar_label, shrink=0.75)
        save_formats(fig, out, "spatial_enrichment")
    (out / "spatial_enrichment.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8",
    )
    return summary
