"""Check that a release is refused unless the version and changelog agree."""

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPT_PATH = Path(__file__).resolve().parents[1] / ".github" / "scripts" / "check_release.py"
SPEC = importlib.util.spec_from_file_location("check_release", SCRIPT_PATH)
CHECK_RELEASE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECK_RELEASE)


def _repository(tmp_path, monkeypatch, version, heading, returncode=0):
    """Supply a package version, a changelog heading, and the tags on origin."""
    (tmp_path / "ofiber").mkdir()
    (tmp_path / "ofiber" / "__init__.py").write_text(f'__version__ = "{version}"\n', encoding="utf-8")
    older = "1.9.0 (2026-01-01)\n------------------\n* an older change\n"
    changelog = f"Changelog\n=========\n\n{heading}\n{'-' * len(heading)}\n* a change\n\n{older}"
    (tmp_path / "CHANGELOG.rst").write_text(changelog, encoding="utf-8")
    monkeypatch.setattr(CHECK_RELEASE, "ROOT", tmp_path)
    tags = "a\trefs/tags/v0.6.2\nb\trefs/tags/1.9.0\nc\trefs/tags/1.10.0\nd\trefs/tags/nightly\n"
    result = SimpleNamespace(returncode=returncode, stdout=tags, stderr="no network")
    monkeypatch.setattr(CHECK_RELEASE.subprocess, "run", lambda *args, **kwargs: result)


def test_new_version_with_a_dated_heading_is_ready(tmp_path, monkeypatch, capsys):
    """A version above every tag with a matching changelog section passes."""
    _repository(tmp_path, monkeypatch, "1.10.1", "1.10.1 (2026-12-13)")
    CHECK_RELEASE.main()
    assert "1.10.1 is ready" in capsys.readouterr().out


@pytest.mark.parametrize(
    "version, heading, message",
    [
        ("1.10.0", "1.10.0 (2026-12-13)", "1.10.0 is already released"),
        ("1.9.1", "1.9.1 (2026-12-13)", "1.10.0 is already released"),
        ("1.11", "1.11 (2026-12-13)", "not X.Y.Z"),
        ("1.11.0", "Unreleased", 'starts with "Unreleased"'),
        ("1.11.0", "1.11.0", "YYYY-MM-DD"),
        ("1.11.0", "1.10.1 (2026-12-13)", 'starts with "1.10.1'),
        ("1.11.0", "1.11.0 (2026-02-30)", "not a valid date"),
    ],
)
def test_release_is_refused(tmp_path, monkeypatch, version, heading, message):
    """Each way of being unprepared stops the release and says why."""
    _repository(tmp_path, monkeypatch, version, heading)
    with pytest.raises(SystemExit, match=message):
        CHECK_RELEASE.main()


def test_release_is_refused_when_origin_cannot_be_read(tmp_path, monkeypatch):
    """Unknown tags must not be mistaken for an absence of releases."""
    _repository(tmp_path, monkeypatch, "1.11.0", "1.11.0 (2026-12-13)", returncode=128)
    with pytest.raises(SystemExit, match="could not read the tags"):
        CHECK_RELEASE.main()
