"""Update CITATION.cff and README.rst from the triggering GitHub release.

- Reads the tag and publication date from the GitHub release event.
- Verifies that the tag matches __version__ in the tagged source.
- Updates:
    * CITATION.cff:
        - date-released  <- from GitHub latest release
        - version        <- from __init__.__version__
        - preferred-citation.year    (if present)
        - preferred-citation.version (if present)
    * README.rst:
        - year in the prose citation line ("Prahl, S. (YYYY).")
        - Version in the prose citation "(Version X.Y.Z)"
        - year in the BibTeX key "@software{<repo>_prahl_YYYY,"
        - year field "year      = {YYYY},"
        - version field "version   = {X.Y.Z},"

The Zenodo DOI and URL are assumed to be stable and are not modified.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path

import yaml

# --------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------
REPO = "ofiber"


def _version_from_source(content: str) -> str:
    """Extract __version__ from package source text."""
    m = re.search(r"__version__\s*=\s*['\"]([^'\"]+)['\"]", content)
    if not m:
        raise RuntimeError("Could not find __version__ in tagged ofiber/__init__.py")
    return m.group(1).strip()


def get_release_details() -> tuple[str, str, str]:
    """Return date, year, and version from the release event and tagged source."""
    event_path = Path(os.environ["GITHUB_EVENT_PATH"])
    release = json.loads(event_path.read_text(encoding="utf-8"))["release"]
    tag = release["tag_name"]
    published_at = release["published_at"]
    if not tag or not published_at:
        raise ValueError("Release event is missing a tag or publication date")

    source = subprocess.run(
        ["git", "show", f"refs/tags/{tag}:{REPO}/__init__.py"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    version = _version_from_source(source)
    if tag.removeprefix("v") != version:
        raise ValueError(f"Release tag {tag} does not match tagged package version {version}")

    release_date = published_at.split("T", maxsplit=1)[0]
    year = release_date.split("-", maxsplit=1)[0]
    print(f"GitHub release {tag} → version {version}, date {release_date}")
    return release_date, year, version


def main() -> None:
    """Update CITATION.cff and README.rst from the triggering release."""
    # --------------------------------------------------------------------
    # Get data
    # --------------------------------------------------------------------
    release_date, year, version = get_release_details()

    # --------------------------------------------------------------------
    # Update CITATION.cff
    # --------------------------------------------------------------------
    citation_path = Path("CITATION.cff")
    if citation_path.exists():
        with citation_path.open("r", encoding="utf-8") as f:
            cff_data = yaml.safe_load(f)

        if not isinstance(cff_data, dict):
            raise RuntimeError("CITATION.cff does not contain a YAML mapping at top level.")

        cff_changed = False

        # Top-level date-released from GitHub
        if cff_data.get("date-released") != release_date:
            cff_data["date-released"] = release_date
            cff_changed = True

        # Top-level version from __init__.__version__
        if cff_data.get("version") != version:
            cff_data["version"] = version
            cff_changed = True

        # Optional: preferred-citation block (if present)
        preferred = cff_data.get("preferred-citation")
        if isinstance(preferred, dict):
            # year
            if str(preferred.get("year")) != str(year):
                preferred["year"] = int(year) if year.isdigit() else year
                cff_changed = True

            # version
            if preferred.get("version") != version:
                preferred["version"] = version
                cff_changed = True

            cff_data["preferred-citation"] = preferred

        if cff_changed:
            with citation_path.open("w", encoding="utf-8") as f:
                yaml.dump(cff_data, f, sort_keys=False)
            print(f"CITATION.cff updated → version: {version}, date: {release_date}")
        else:
            print("CITATION.cff: no change in release date, version, or preferred-citation.")
    else:
        print("CITATION.cff not found; skipping CITATION.cff update.")

    # --------------------------------------------------------------------
    # Update citation block in README.rst
    # --------------------------------------------------------------------
    readme_path = Path("README.rst")
    if not readme_path.exists():
        print("README.rst not found; skipping README citation update.")
    else:
        text = readme_path.read_text(encoding="utf-8")
        original_text = text

        # 1. Prose citation year:
        #    Prahl, S. (2025). *ofiber: ...* (Version 0.9.0) [Computer software]. ...
        text = re.sub(
            r"(Prahl,\s*S\.\s*\()(\d{4})(\)\.)",
            lambda m: f"{m.group(1)}{year}{m.group(3)}",
            text,
        )

        # 2. Prose citation version: "(Version X.Y.Z)"
        text = re.sub(
            r"\(Version [^)]+\)",
            f"(Version {version})",
            text,
        )

        # 3. BibTeX key:
        #    @software{ofiber_prahl_2025,
        # Make this generic over the repo name: "<whatever>_prahl_YYYY"
        text = re.sub(
            r"(@software\{[A-Za-z0-9_]+_prahl_)(\d{4})(\s*,)",
            lambda m: f"{m.group(1)}{year}{m.group(3)}",
            text,
        )

        # 4. BibTeX year field:
        #    year      = {2025},
        text = re.sub(
            r"(year\s*=\s*\{)(\d{4})(\s*\},)",
            lambda m: f"{m.group(1)}{year}{m.group(3)}",
            text,
        )

        # 5. BibTeX version field:
        #    version   = {0.9.0},
        text = re.sub(
            r"(version\s*=\s*\{)([^}]+)(\s*\},)",
            lambda m: f"{m.group(1)}{version}{m.group(3)}",
            text,
        )

        if text != original_text:
            readme_path.write_text(text, encoding="utf-8")
            print(f"README.rst citation block updated → version: {version}, year: {year}")
        else:
            print("README.rst citation block already up to date.")


if __name__ == "__main__":
    main()
