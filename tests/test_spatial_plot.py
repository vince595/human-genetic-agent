import gzip
import json

import numpy as np
import pytest
from matplotlib.figure import Figure

from hga.spatial_plot import plot_spatial


def _inputs(tmp_path):
    results = tmp_path / "slice_height.csv.gz"
    with gzip.open(results, "wt") as writer:
        writer.write("spot,beta,se,z,p\nB,-2,1,-2,0.97\n001,19,1,19,1e-300\n")
    coords = tmp_path / "spatial.tsv"
    coords.write_text("spot\tx\ty\n001\t3\t4\nB\t5\t9\nC\t7\t2\n")
    return results, coords


def test_matches_official_csv_and_exports_formats(tmp_path):
    results, coords = _inputs(tmp_path)
    out = tmp_path / "out"
    summary = plot_spatial(results, coords, out)
    assert summary["plotted_spots"] == 2
    assert summary["coordinate_only_spots"] == 1
    assert summary["result_only_spots"] == 0
    assert json.loads((out / "spatial_enrichment.json").read_text()) == summary
    assert (out / "spatial_enrichment.pdf").read_bytes().startswith(b"%PDF")
    assert (out / "spatial_enrichment.png").read_bytes().startswith(b"\x89PNG")
    assert "Spatial LDSC" in (out / "spatial_enrichment.svg").read_text(encoding="utf-8")


@pytest.mark.parametrize("orientation,flip_x,flip_y", [
    ("data", False, False), ("image", False, True),
    ("flip-x", True, False), ("flip-both", True, True),
])
def test_orientation_is_explicit_and_preserves_values(tmp_path, monkeypatch, orientation, flip_x, flip_y):
    results, coords = _inputs(tmp_path)
    checked = []

    def inspect(fig, path, **kwargs):
        ax = fig.axes[0]
        assert bool(ax.xaxis_inverted()) == flip_x
        assert bool(ax.yaxis_inverted()) == flip_y
        assert ax.get_aspect() == 1.0
        offsets = ax.collections[-1].get_offsets()
        assert {tuple(point) for point in offsets} == {(3, 4), (5, 9)}
        assert list(ax.collections[-1].get_array()) == [-2, 19]
        checked.append(path.suffix)

    monkeypatch.setattr(Figure, "savefig", inspect)
    plot_spatial(results, coords, tmp_path / "out", score="beta", orientation=orientation)
    assert set(checked) == {".pdf", ".svg", ".png"}


def test_fails_on_duplicated_coordinates_and_unexpected_result_only_spots(tmp_path, monkeypatch):
    results, coords = _inputs(tmp_path)
    monkeypatch.setattr(Figure, "savefig", lambda *args, **kwargs: None)
    coords.write_text("spot\tx\ty\n001\t3\t4\n001\t7\t2\n")
    with pytest.raises(ValueError, match="Duplicate spot IDs"):
        plot_spatial(results, coords, tmp_path / "out")
    coords.write_text("spot\tx\ty\n001\t3\t4\nC\t7\t2\n")
    with pytest.raises(ValueError, match="lack coordinates"):
        plot_spatial(results, coords, tmp_path / "out")
    summary = plot_spatial(results, coords, tmp_path / "out", allow_unmatched_results=True)
    assert (summary["plotted_spots"], summary["result_only_spots"]) == (1, 1)


def test_rejects_out_of_range_p(tmp_path):
    _, coords = _inputs(tmp_path)
    results = tmp_path / "bad.csv"
    results.write_text("spot,p\n001,0\nB,.2\n")
    with pytest.raises(ValueError, match="must be in"):
        plot_spatial(results, coords, tmp_path / "out")


def test_reads_anndata_spatial_without_requiring_expression(tmp_path, monkeypatch):
    anndata = pytest.importorskip("anndata")
    results, _ = _inputs(tmp_path)
    data = anndata.AnnData(np.zeros((2, 1)))
    data.obs_names = ["001", "B"]
    data.obsm["spatial"] = np.array([[1, 3], [5, 9]])
    path = tmp_path / "spatial.h5ad"
    data.write_h5ad(path)
    monkeypatch.setattr(Figure, "savefig", lambda *args, **kwargs: None)
    summary = plot_spatial(results, path, tmp_path / "out")
    assert summary["plotted_spots"] == 2
