"""Check that the citation files are updated and compared with the version correctly."""

import importlib.util
from pathlib import Path

import pytest
import yaml

SCRIPT_PATH = Path(__file__).resolve().parents[1] / ".github" / "scripts" / "update_citation.py"
SPEC = importlib.util.spec_from_file_location("update_citation", SCRIPT_PATH)
UPDATE_CITATION = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(UPDATE_CITATION)


@pytest.fixture(name="repo")
def _repo(tmp_path, monkeypatch):
    """Create a repository at version 1.2.3 with citation files that are out of date."""
    (tmp_path / "ofiber").mkdir()
    (tmp_path / "ofiber" / "__init__.py").write_text('__version__ = "1.2.3"\n', encoding="utf-8")
    (tmp_path / "CITATION.cff").write_text(
        "version: 1.0.0\ndate-released: '2025-01-01'\npreferred-citation:\n  year: 2025\n  version: 1.0.0\n",
        encoding="utf-8",
    )
    (tmp_path / "README.rst").write_text(
        "Prahl, S. (2025). ofiber (Version 1.0.0)\n"
        "@software{ofiber_prahl_2025,\n"
        "  year = {2025},\n"
        "  version = {1.0.0},\n",
        encoding="utf-8",
    )
    (tmp_path / "CHANGELOG.rst").write_text(
        "1.2.3 (unreleased)\n------------------\n* a change\n\n1.0.0 (2025-01-01)\n------------------\n* older\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_update_writes_the_version_and_date_everywhere(repo):
    """The citation file, README, and changelog get the same version and date."""
    assert UPDATE_CITATION.main(["--date", "2026-12-02"]) == 0

    cff = yaml.safe_load((repo / "CITATION.cff").read_text(encoding="utf-8"))
    readme = (repo / "README.rst").read_text(encoding="utf-8")
    changelog = (repo / "CHANGELOG.rst").read_text(encoding="utf-8")
    assert cff["version"] == cff["preferred-citation"]["version"] == "1.2.3"
    assert cff["date-released"] == "2026-12-02"
    assert cff["preferred-citation"]["year"] == 2026
    assert "Prahl, S. (2026). ofiber (Version 1.2.3)" in readme
    assert "@software{ofiber_prahl_2026," in readme
    assert "year = {2026}" in readme
    assert "version = {1.2.3}" in readme
    assert changelog.startswith("1.2.3 (2026-12-02)\n------------------\n")
    assert "1.0.0 (2025-01-01)" in changelog


@pytest.mark.parametrize("tag", ["1.2.3", "v1.2.3"])
def test_check_accepts_a_matching_tag(repo, tag):
    """A tag with or without a v passes once the files are updated."""
    assert repo.is_dir()
    UPDATE_CITATION.main(["--date", "2026-12-02"])
    assert UPDATE_CITATION.main(["--check", "--tag", tag]) == 0


def test_check_rejects_a_mismatched_tag(repo, capsys):
    """A release with a tag that disagrees with the package must stop."""
    assert repo.is_dir()
    UPDATE_CITATION.main(["--date", "2026-12-02"])
    assert UPDATE_CITATION.main(["--check", "--tag", "1.2.4"]) == 1
    assert "1.2.4 does not match" in capsys.readouterr().err


def test_check_rejects_files_that_were_not_updated(repo, capsys):
    """An unreleased changelog entry and old citations are all reported."""
    assert repo.is_dir()
    assert UPDATE_CITATION.main(["--check"]) == 1
    errors = capsys.readouterr().err
    assert "unreleased" in errors
    assert "CITATION.cff version is 1.0.0" in errors
    assert "README.rst BibTeX version" in errors
