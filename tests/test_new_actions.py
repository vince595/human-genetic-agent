import json
import tomllib
from pathlib import Path

from hga import __version__
from hga.agent import act


def test_package_and_manifest_version():
    conf = Path(__file__).resolve().parents[1] / "pyproject.toml"
    assert __version__ == tomllib.loads(conf.read_text(encoding="utf-8"))["project"]["version"]


def test_registered_spatial_report_and_figure_hash(tmp_path):
    root = tmp_path
    (root / "studies").mkdir()
    (root / "study.csv").write_text("spot,beta,se,z,p\nX,2,1,2,.023\nY,-2,1,-2,.977\n")
    (root / "coord.tsv").write_text("spot\tx\ty\nX\t1\t1\nY\t2\t1\n")
    spec = {"tasks": ["spatial_plot"], "spatial_results": "study.csv", "spatial_coords": "coord.tsv",
            "spatial_orientation": "image", "synthetic": True}
    (root / "studies" / "toy.json").write_text(json.dumps(spec))
    result = act(root, "toy", None, True)
    assert result["steps"] == ["spatial_plot"]
    run = (root / result["report"]).parent
    index = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    assert set(index["outputs"]) >= {"spatial_enrichment.png", "spatial_enrichment.pdf", "spatial_enrichment.svg"}
    assert "spatial_enrichment.png" in (root / result["report"]).read_text(encoding="utf-8")
