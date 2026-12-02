"""Check that citation updates use one release event and its tagged source."""

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

SCRIPT_PATH = Path(__file__).resolve().parents[1] / ".github" / "scripts" / "update_citation.py"
SPEC = importlib.util.spec_from_file_location("update_citation", SCRIPT_PATH)
UPDATE_CITATION = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(UPDATE_CITATION)


def _release_event(tmp_path, monkeypatch, tag):
    """Supply a release event and the version stored at its tag."""
    event_path = tmp_path / "event.json"
    event_path.write_text(json.dumps({"release": {"tag_name": tag, "published_at": "2026-12-02T10:00:00Z"}}))
    monkeypatch.setenv("GITHUB_EVENT_PATH", str(event_path))
    monkeypatch.setattr(
        UPDATE_CITATION.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(stdout='__version__ = "1.2.3"'),
    )


def test_release_details_match_tagged_source(tmp_path, monkeypatch):
    """A v-prefixed tag and its tagged source determine the citation version."""
    _release_event(tmp_path, monkeypatch, "v1.2.3")
    assert UPDATE_CITATION.get_release_details() == ("2026-12-02", "2026", "1.2.3")


def test_release_details_reject_mismatched_tag(tmp_path, monkeypatch):
    """A release with a tag that disagrees with package source must stop."""
    _release_event(tmp_path, monkeypatch, "v1.2.4")
    with pytest.raises(ValueError, match="does not match"):
        UPDATE_CITATION.get_release_details()


def test_citation_files_receive_the_same_release_details(tmp_path, monkeypatch):
    """The citation file and README both use the event date and tagged version."""
    _release_event(tmp_path, monkeypatch, "1.2.3")
    (tmp_path / "CITATION.cff").write_text(
        "version: 1.0.0\ndate-released: '2025-01-01'\npreferred-citation:\n  year: 2025\n  version: 1.0.0\n"
    )
    (tmp_path / "README.rst").write_text(
        "Prahl, S. (2025). ofiber (Version 1.0.0)\n"
        "@software{ofiber_prahl_2025,\n"
        "  year = {2025},\n"
        "  version = {1.0.0},\n"
    )
    monkeypatch.chdir(tmp_path)

    UPDATE_CITATION.main()

    cff = yaml.safe_load((tmp_path / "CITATION.cff").read_text())
    readme = (tmp_path / "README.rst").read_text()
    assert cff["version"] == cff["preferred-citation"]["version"] == "1.2.3"
    assert cff["date-released"] == "2026-12-02"
    assert cff["preferred-citation"]["year"] == 2026
    assert "Prahl, S. (2026). ofiber (Version 1.2.3)" in readme
    assert "@software{ofiber_prahl_2026," in readme
    assert "year = {2026}" in readme
    assert "version = {1.2.3}" in readme
