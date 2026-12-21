import json
import re
import sys
from pathlib import Path

from hga.cli import main
from hga.plan import TASKS, Study


def test_all_local_links_and_examples():
    root = Path(__file__).resolve().parents[1]
    for path in [root / "README.md", *root.glob("docs/*.md")]:
        text = path.read_text(encoding="utf8")
        assert "@DOCS@" not in text
        for link in re.findall(r"\]\(([^)]+)\)", text):
            if "://" not in link:
                assert (path.parent / link.split("#")[0]).exists(), (path.name, link)
        for block in re.findall(r"(?:\x60{3}|~{3})json\n(.*?)\n(?:\x60{3}|~{3})", text, re.S):
            config = json.loads(block)
            if "tasks" in config:
                Study.model_validate(config)
    for path in [root / "README.md", root / "docs/README.zh-CN.md"]:
        text = path.read_text(encoding="utf8")
        assert all(f"\x60{action}\x60" in text for action in TASKS)


def test_print_schema(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["hga", "schema"])
    assert main() == 0
    result = json.loads(capsys.readouterr().out)
    assert set(result["properties"]["tasks"]["items"]["enum"]) == set(TASKS)
    assert result["additionalProperties"] is False
