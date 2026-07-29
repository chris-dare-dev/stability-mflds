"""Regression suite for the ``obsidian-strip`` git clean filter.

Guards ``scripts/strip-obsidian-frontmatter.py``, which CLAUDE.md ("Obsidian
frontmatter is stripped, not forbidden") and ``.gitattributes`` wire in as the
clean filter for ``CLAUDE.md`` / ``README.md`` / ``docs/*.md``. A defect here is
silent and destructive by construction: the filter is the last thing to touch a
blob before it is written to the object store, so anything it drops is simply
absent from the commit, with no diff to review and no error to notice.

The defect this suite exists for (fixed 2026-07-28)
---------------------------------------------------
The vault stamper ``<vault>/.obsidian/add_properties.py`` MERGES its keys into
whatever frontmatter block a file already has -- it fills in only the keys that
are missing. So a stamped block legitimately carries vault keys AND repo-owned
keys. The filter used to drop the ENTIRE block on sight of a ``project:``
marker, taking the repo-owned keys with it. In the sibling repo
``options-signal-engine`` that silently ate the ``last_reviewed:`` /
``review_period_days:`` doc-review-cadence governance out of two documents; it
surfaced only as an unexplained ``-5`` line diff that looked hand-authored.

The filter is now key-selective: it removes only the keys the stamper owns
(``project`` / ``type`` / ``status`` / ``authorship``) plus the mirrored
``project/`` / ``type/`` / ``authorship/`` tag families, and drops the block
whole only when nothing else is left in it.

Three properties are load-bearing and each is pinned below:

* **Selectivity** -- repo-owned keys survive a stamped block (the regression).
* **Idempotence** -- a clean filter runs on already-clean content constantly
  (every ``git add``, ``git stash``, ``git diff``); a non-idempotent one makes
  a file permanently dirty.
* **Fail-safe** -- on any error it must pass stdin through UNCHANGED. A clean
  filter that raises truncates the blob and silently commits an empty file.

Loads the non-package script via ``importlib`` (it lives under ``scripts/``, not
the installed package) for the unit cases, and additionally exercises the real
stdin -> stdout subprocess path that git actually invokes.
"""

import importlib.util
import re
import subprocess
import sys
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[1]
_SCRIPT = _REPO / "scripts" / "strip-obsidian-frontmatter.py"


def _load():
    spec = importlib.util.spec_from_file_location("strip_obsidian_frontmatter", _SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


strip = _load().strip

# A full stamp exactly as add_properties.py writes it (flat keys + mirrored tags).
STAMP = (
    "project: stability-mflds\n"
    "type: doc\n"
    "authorship: agent-generated\n"
    "tags:\n"
    "- project/stability-mflds\n"
    "- type/doc\n"
    "- authorship/agent-generated\n"
)
BODY = "\n# Title\n\nProse.\n"


# --------------------------------------------------------------------------- #
# Selectivity -- the regression this suite exists for.                        #
# --------------------------------------------------------------------------- #
def test_repo_owned_keys_survive_a_stamped_block():
    got = strip(f"---\nlast_reviewed: 2026-05-13\nreview_period_days: 365\n{STAMP}---\n{BODY}")
    assert got == f"---\nlast_reviewed: 2026-05-13\nreview_period_days: 365\n---\n{BODY}"


def test_selectivity_is_order_independent():
    """The stamper appends, but a hand-edit may put repo keys after the stamp."""
    assert strip(f"---\n{STAMP}last_reviewed: 2026-05-13\n---\n{BODY}") == (
        f"---\nlast_reviewed: 2026-05-13\n---\n{BODY}"
    )


def test_multiline_repo_owned_value_survives_intact():
    assert strip("---\nproject: x\ntype: doc\nreview:\n  owner: chris\n  period: 365\n---\n\n# T\n") == (
        "---\nreview:\n  owner: chris\n  period: 365\n---\n\n# T\n"
    )


@pytest.mark.parametrize(
    "block, expected",
    [
        # Block list: the author's own tag survives, the mirrored ones go.
        ("tags:\n- project/x\n- type/doc\n- research/alpha\n", "---\ntags:\n- research/alpha\n---\n\n# T\n"),
        # Inline flow list, partially owned.
        ("tags: [project/x, type/doc, keepme]\n", "---\ntags: [keepme]\n---\n\n# T\n"),
        # Inline flow list, wholly owned -> the key goes, and so does the block.
        ("tags: [project/x, type/doc]\n", "# T\n"),
        # Scalar form, wholly owned.
        ("tags: type/doc\n", "# T\n"),
    ],
)
def test_author_tags_survive_but_mirrored_tags_are_removed(block, expected):
    assert strip(f"---\nproject: x\n{block}---\n\n# T\n") == expected


# --------------------------------------------------------------------------- #
# Unchanged behaviour -- the filter must stay conservative.                    #
# --------------------------------------------------------------------------- #
def test_purely_vault_block_is_still_dropped_whole():
    assert strip(f"---\n{STAMP}---\n{BODY}") == BODY.lstrip("\n")


def test_frontmatter_without_a_vault_marker_is_untouched():
    doc = "---\nlast_reviewed: 2026-05-13\n---\n\n# T\n"
    assert strip(doc) == doc


def test_document_without_frontmatter_is_untouched():
    assert strip("# Title\n\nbody\n") == "# Title\n\nbody\n"


def test_crlf_is_normalised_to_lf():
    assert strip(f"---\r\nlast_reviewed: 2026-05-13\r\n{STAMP}---\r\n\r\n# T\r\n") == (
        "---\nlast_reviewed: 2026-05-13\n---\n\n# T\n"
    )


def test_related_notes_footer_is_stripped():
    assert strip("# T\n\nbody\n\n---\n\n## Related notes (Obsidian)\n\n- [[x]]\n") == "# T\n\nbody\n"


# --------------------------------------------------------------------------- #
# Idempotence -- a clean filter re-runs on already-clean content constantly.   #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "doc",
    [
        f"---\nlast_reviewed: 2026-05-13\n{STAMP}---\n{BODY}",  # merged block
        f"---\n{STAMP}---\n{BODY}",                              # pure vault block
        "---\nproject: x\ntags:\n- project/x\n- research/alpha\n---\n\n# T\n",
        "# Title\n\nbody\n",                                     # nothing to do
    ],
)
def test_strip_is_idempotent(doc):
    once = strip(doc)
    assert strip(once) == once


# --------------------------------------------------------------------------- #
# Composition with .githooks/pre-commit.                                      #
# --------------------------------------------------------------------------- #
def test_output_never_trips_the_pre_commit_guard():
    """``has_vault_frontmatter()`` greps the staged block for project/type/
    authorship. A block the filter leaves behind holds only repo-owned keys, so
    the hook must not fire on it -- otherwise a doc with legitimate frontmatter
    becomes uncommittable."""
    out = strip(f"---\nlast_reviewed: 2026-05-13\nreview_period_days: 365\n{STAMP}---\n{BODY}")
    assert out.startswith("---\n")  # a block genuinely survives here
    block = out.split("---\n")[1]   # what the hook's `sed -n '2,/^---/p'` sees
    assert re.search(r"(?m)^[ \t]*(project|type|authorship)[ \t]*:", block) is None


# --------------------------------------------------------------------------- #
# The real invocation path: git runs this as a subprocess over stdin/stdout.   #
# --------------------------------------------------------------------------- #
def _run(payload: bytes) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(_SCRIPT)], input=payload, capture_output=True)


def test_subprocess_roundtrip_matches_the_in_process_result():
    doc = f"---\nlast_reviewed: 2026-05-13\n{STAMP}---\n{BODY}"
    proc = _run(doc.encode("utf-8"))
    assert proc.returncode == 0
    assert proc.stdout.decode("utf-8") == strip(doc)


def test_undecodable_input_passes_through_unchanged():
    """Fail-safe: a raising filter truncates the blob and commits an empty file."""
    raw = b"\xff\xfe not utf-8 \x00"
    proc = _run(raw)
    assert proc.returncode == 0
    assert proc.stdout == raw
