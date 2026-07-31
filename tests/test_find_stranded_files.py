"""Regression suite for ``scripts/find-stranded-files.py``.

The detector answers "has a ref-only branch move silently stranded any file?" — a
question `git status` cannot answer, because a stranded file is reported as an
ordinary ` M` modification. A detector that quietly stops detecting is worse than
no detector: a clean run reads as "nothing is stranded" when it may mean "the
check broke". So the positive cases below are the load-bearing ones.

Each test builds a real throwaway repository with real git, then drives the exact
sequence that produces the defect:

    commit A (old content) -> commit B (new content) -> check out A
    -> `git update-ref refs/heads/master B`

which leaves HEAD at B, the working tree at A's content, and the file reported as
modified. That is the shape observed 2026-07-24 in options-signal-engine.

Two properties are pinned beyond plain detection:

* **No false positive on a genuine edit.** An ordinary uncommitted change must not
  be flagged — otherwise the tool cries wolf on every working tree and gets
  ignored, which is the same as not having it.
* **No false positive on filtered content.** This repo routes tracked markdown
  through the ``obsidian-strip`` clean filter, so the comparison must go through
  ``git diff`` (filters applied) and never raw ``git hash-object``. A filter-blind
  detector would flag every stamped file in the repo.

Loads the non-package script via ``importlib`` (it lives under ``scripts/``, not the
installed package), following tests/test_examples.py.
"""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[1]
_SCRIPT = _REPO / "scripts" / "find-stranded-files.py"


def _load():
    spec = importlib.util.spec_from_file_location("find_stranded_files", _SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fsf = _load()


def _git(repo, *args, check=True):
    r = subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, encoding="utf-8", errors="replace"
    )
    if check and r.returncode != 0:
        raise AssertionError(f"git {' '.join(args)} failed: {r.stderr}")
    return r


def _init(tmp_path, name):
    repo = tmp_path / name
    repo.mkdir()
    _git(repo, "init", "-q", ".")
    _git(repo, "config", "user.email", "t@example.invalid")
    _git(repo, "config", "user.name", "T")
    _git(repo, "config", "commit.gpgsign", "false")
    return repo


def _commit(repo, path, content, message):
    (repo / path).write_text(content, encoding="utf-8", newline="\n")
    _git(repo, "add", path)
    _git(repo, "commit", "-q", "-m", message)
    return _git(repo, "rev-parse", "HEAD").stdout.strip()


def _strand(tmp_path, name="stranded"):
    """Build a repo in the exact post-`update-ref` stranded state."""
    repo = _init(tmp_path, name)
    old = _commit(repo, "guarded.py", "PRE-FIX bytes\n", "pre-fix")
    new = _commit(repo, "guarded.py", "FIXED bytes\n", "the fix")
    _git(repo, "checkout", "-q", old)
    _git(repo, "checkout", "-q", "-B", "master", old)
    _git(repo, "update-ref", "refs/heads/master", new)  # the defect
    return repo, old, new


class TestDetectsTheStrand:

    def test_stranded_file_is_reported(self, tmp_path):
        repo, old, _ = _strand(tmp_path)
        hits = fsf.scan_stranded(repo)
        assert [h["path"] for h in hits] == ["guarded.py"]
        assert hits[0]["commit"] == old
        assert hits[0]["distance"] == 1

    def test_the_precondition_actually_holds(self, tmp_path):
        """Guard the fixture itself: HEAD must carry the fix while disk carries the
        old bytes, or the test would pass for the wrong reason."""
        repo, _, new = _strand(tmp_path)
        assert _git(repo, "rev-parse", "HEAD").stdout.strip() == new
        assert (repo / "guarded.py").read_text(encoding="utf-8") == "PRE-FIX bytes\n"
        assert "guarded.py" in _git(repo, "status", "--porcelain").stdout

    def test_empty_reflog_entry_is_reported(self, tmp_path):
        repo, _, new = _strand(tmp_path)
        entries = fsf.scan_empty_reflogs(repo)
        assert entries, "the update-ref left no empty-message reflog entry"
        assert any(e["new"] == new[:8] for e in entries)

    def test_script_exits_1_on_a_strand(self, tmp_path):
        repo, _, _ = _strand(tmp_path)
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT), str(repo)], capture_output=True, encoding="utf-8", errors="replace"
        )
        assert proc.returncode == 1
        assert "guarded.py" in proc.stdout


class TestNoFalsePositives:

    def test_a_genuine_edit_is_not_flagged(self, tmp_path):
        repo = _init(tmp_path, "genuine")
        _commit(repo, "f.py", "one\n", "a")
        _commit(repo, "f.py", "two\n", "b")
        (repo / "f.py").write_text("three - never committed\n", encoding="utf-8", newline="\n")
        assert fsf.scan_stranded(repo) == []

    def test_reverting_by_hand_to_an_old_version_is_flagged(self, tmp_path):
        """Byte-identity with history is the signal, whatever produced it — an
        intentional hand revert is indistinguishable and SHOULD surface, since it
        is exactly as dangerous to commit-sweep."""
        repo = _init(tmp_path, "handrevert")
        _commit(repo, "f.py", "one\n", "a")
        _commit(repo, "f.py", "two\n", "b")
        (repo / "f.py").write_text("one\n", encoding="utf-8", newline="\n")
        assert [h["path"] for h in fsf.scan_stranded(repo)] == ["f.py"]

    def test_clean_tree_yields_nothing(self, tmp_path):
        repo = _init(tmp_path, "clean")
        _commit(repo, "f.py", "one\n", "a")
        assert fsf.scan_stranded(repo) == []
        assert fsf.scan_empty_reflogs(repo) == []

    def test_untracked_files_are_ignored(self, tmp_path):
        repo = _init(tmp_path, "untracked")
        _commit(repo, "f.py", "one\n", "a")
        (repo / "stray.py").write_text("one\n", encoding="utf-8", newline="\n")
        assert fsf.modified_files(repo) == []
        assert fsf.scan_stranded(repo) == []

    def test_clean_filter_output_is_not_a_false_positive(self, tmp_path):
        """A content-rewriting clean filter must not make an unchanged file look
        stranded — the comparison has to run through `git diff`, not raw bytes.
        Mirrors this repo's own obsidian-strip setup."""
        repo = _init(tmp_path, "filtered")
        flt = repo / "strip.py"
        flt.write_text(
            "import sys\n"
            "d = sys.stdin.buffer.read().decode('utf-8')\n"
            "sys.stdout.buffer.write(d.replace('DROPME\\n', '').encode('utf-8'))\n",
            encoding="utf-8",
            newline="\n",
        )
        (repo / ".gitattributes").write_text("doc.md filter=striptest\n", encoding="utf-8", newline="\n")
        _git(repo, "config", "filter.striptest.clean", f'"{sys.executable}" "{flt}"')
        _git(repo, "config", "filter.striptest.smudge", "cat")
        _commit(repo, "doc.md", "DROPME\nreal content\n", "a")
        _commit(repo, "other.md", "x\n", "b")
        # Rewrite doc.md with the stamp back on disk — post-filter it is unchanged.
        (repo / "doc.md").write_text("DROPME\nreal content\n", encoding="utf-8", newline="\n")
        assert fsf.scan_stranded(repo) == []


class TestStagedMode:
    """`--staged` is what .githooks/pre-commit runs. It inspects the INDEX, so it
    catches exactly what the commit would record, and stays SILENT when clean --
    a hook that prints on every commit trains people to ignore it."""

    def test_staged_strand_is_detected(self, tmp_path):
        repo, old, _ = _strand(tmp_path)
        _git(repo, "add", "guarded.py")
        hits = fsf.scan_stranded_staged(repo)
        assert [h["path"] for h in hits] == ["guarded.py"]
        assert hits[0]["commit"] == old

    def test_a_fresh_strand_is_caught_without_any_git_add(self, tmp_path):
        """`update-ref` leaves the INDEX stale as well as the working tree, so the
        file reads as already-staged (`M ` in porcelain) and a bare `git commit`
        would record the revert with no `git add` anywhere. The hook must catch
        that, which is the whole reason it inspects the index."""
        repo, _, _ = _strand(tmp_path)
        assert _git(repo, "status", "--porcelain").stdout.startswith("M ")
        assert [h["path"] for h in fsf.scan_stranded_staged(repo)] == ["guarded.py"]

    def test_a_strand_confined_to_the_worktree_is_not_reported(self, tmp_path):
        """Once the index is refreshed to HEAD (any `git reset`/`git add` cycle),
        only the working tree is stale. A commit would record nothing bad, so
        staged mode must stay quiet — the full scan is what surfaces this one."""
        repo, _, _ = _strand(tmp_path)
        _git(repo, "reset", "-q")  # index := HEAD, working tree untouched
        assert fsf.scan_stranded_staged(repo) == []
        assert [h["path"] for h in fsf.scan_stranded(repo)] == ["guarded.py"]

    def test_a_genuine_staged_edit_is_not_flagged(self, tmp_path):
        repo = _init(tmp_path, "genuine_staged")
        _commit(repo, "f.py", "one\n", "a")
        _commit(repo, "f.py", "two\n", "b")
        (repo / "f.py").write_text("three\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "f.py")
        assert fsf.scan_stranded_staged(repo) == []

    def test_a_newly_added_file_is_not_flagged(self, tmp_path):
        repo = _init(tmp_path, "added")
        _commit(repo, "f.py", "one\n", "a")
        (repo / "new.py").write_text("one\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "new.py")
        assert fsf.scan_stranded_staged(repo) == []

    def test_staged_mode_is_silent_and_zero_when_clean(self, tmp_path):
        repo = _init(tmp_path, "silent")
        _commit(repo, "f.py", "one\n", "a")
        (repo / "f.py").write_text("two\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "f.py")
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT), "--staged", str(repo)],
            capture_output=True, encoding="utf-8", errors="replace",
        )
        assert proc.returncode == 0
        assert proc.stdout.strip() == ""

    def test_staged_mode_exits_1_and_names_the_file(self, tmp_path):
        repo, _, _ = _strand(tmp_path)
        _git(repo, "add", "guarded.py")
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT), "--staged", str(repo)],
            capture_output=True, encoding="utf-8", errors="replace",
        )
        assert proc.returncode == 1
        assert "guarded.py" in proc.stdout
        assert "--no-verify" in proc.stdout  # the documented deliberate override

    def test_staged_blob_comparison_survives_a_clean_filter(self, tmp_path):
        """The index holds POST-filter content, as does every committed blob, so
        hash comparison is exact here. Guard against a future refactor comparing
        raw worktree bytes, which would false-positive on every filtered file."""
        repo = _init(tmp_path, "staged_filtered")
        flt = repo / "strip.py"
        flt.write_text(
            "import sys\n"
            "d = sys.stdin.buffer.read().decode('utf-8')\n"
            "sys.stdout.buffer.write(d.replace('DROPME\\n', '').encode('utf-8'))\n",
            encoding="utf-8", newline="\n",
        )
        (repo / ".gitattributes").write_text("doc.md filter=striptest\n", encoding="utf-8", newline="\n")
        _git(repo, "config", "filter.striptest.clean", f'"{sys.executable}" "{flt}"')
        _git(repo, "config", "filter.striptest.smudge", "cat")
        _commit(repo, "doc.md", "DROPME\nv1\n", "a")
        _commit(repo, "doc.md", "DROPME\nv2\n", "b")
        # Stage a genuine new version, stamp included -> must NOT be flagged.
        (repo / "doc.md").write_text("DROPME\nv3\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "doc.md")
        assert fsf.scan_stranded_staged(repo) == []
        # Now stage a revert to v1's content, stamp included -> MUST be flagged.
        (repo / "doc.md").write_text("DROPME\nv1\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "doc.md")
        assert [h["path"] for h in fsf.scan_stranded_staged(repo)] == ["doc.md"]


class TestPreCommitHookIntegration:
    """End-to-end against the REAL .githooks/pre-commit driving a real `git
    commit`. Covers both content-loss guards the hook carries -- the stranded-file
    check this module's script implements, and the vault-frontmatter check the
    hook implements inline -- because they are one artifact and share a fixture.

    The hook must block what it guards and stay out of the way otherwise; a hook
    that false-blocks gets uninstalled, which is the same as not having one."""

    def _repo_with_hook(self, tmp_path, name):
        repo = _init(tmp_path, name)
        # Simulate a FRESH CLONE, which is the only state the vault-frontmatter
        # guard protects: ``filter.obsidian-strip.clean`` is local git config that
        # ``git clone`` does not carry, so the stamp survives ``git add``. This
        # machine configures the filter GLOBALLY (~/.gitconfig plus
        # ~/.config/git/attributes, which map README.md and friends), which would
        # otherwise strip the stamp even inside a throwaway repo and make the guard
        # untestable here. A repo-local pass-through overrides the global and pins
        # these tests to the hook's behaviour rather than to ambient config.
        _git(repo, "config", "filter.obsidian-strip.clean", "cat")
        hooks = repo / ".githooks"
        hooks.mkdir()
        (hooks / "pre-commit").write_bytes((_REPO / ".githooks" / "pre-commit").read_bytes())
        scripts = repo / "scripts"
        scripts.mkdir()
        (scripts / "find-stranded-files.py").write_bytes(_SCRIPT.read_bytes())
        _git(repo, "config", "core.hooksPath", ".githooks")
        _git(repo, "add", ".githooks/pre-commit", "scripts/find-stranded-files.py")
        _git(repo, "commit", "-q", "-m", "hook + script")
        return repo

    def test_hook_blocks_a_stranded_commit(self, tmp_path):
        repo = self._repo_with_hook(tmp_path, "hookblock")
        old = _commit(repo, "guarded.py", "PRE-FIX\n", "pre-fix")
        new = _commit(repo, "guarded.py", "FIXED\n", "the fix")
        _git(repo, "checkout", "-q", "-B", "master", old)
        _git(repo, "update-ref", "refs/heads/master", new)
        _git(repo, "add", "guarded.py")
        proc = _git(repo, "commit", "-m", "would silently revert the fix", check=False)
        assert proc.returncode != 0, "the hook let a stranded file through"
        assert "guarded.py" in (proc.stdout + proc.stderr)

    def test_hook_allows_an_ordinary_commit(self, tmp_path):
        repo = self._repo_with_hook(tmp_path, "hookpass")
        _commit(repo, "f.py", "one\n", "a")
        (repo / "f.py").write_text("two\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "f.py")
        proc = _git(repo, "commit", "-m", "ordinary edit", check=False)
        assert proc.returncode == 0, f"hook wrongly blocked: {proc.stdout}{proc.stderr}"

    # ---- the vault-frontmatter guard -------------------------------------- #
    # README.md is in the hook's ALLOWED_ROOT_MD, so these exercise the
    # frontmatter guard alone rather than tripping the working-artifact policy.

    STAMP = "---\nproject: bridgeland_stability\ntype: doc\nauthorship: agent-generated\n---\n\n# R\n"

    def test_hook_blocks_vault_frontmatter(self, tmp_path):
        """Without the obsidian-strip filter -- local config a clone does not
        carry -- the stamp reaches the staged blob and would enter history."""
        repo = self._repo_with_hook(tmp_path, "fm_block")
        (repo / "README.md").write_text(self.STAMP, encoding="utf-8", newline="\n")
        _git(repo, "add", "README.md")
        proc = _git(repo, "commit", "-m", "stamped readme", check=False)
        assert proc.returncode != 0, "vault frontmatter was allowed into history"
        assert "README.md" in (proc.stdout + proc.stderr)

    def test_hook_allows_legitimate_frontmatter(self, tmp_path):
        """The docs' own last_reviewed:/review_period_days: cadence block carries
        no vault key and must pass. Blocking it would be the whole-block-dropping
        bug (fixed in the filter at 492de7d) reintroduced in hook form."""
        repo = self._repo_with_hook(tmp_path, "fm_allow")
        (repo / "README.md").write_text(
            "---\nlast_reviewed: 2026-05-13\nreview_period_days: 365\n---\n\n# R\n",
            encoding="utf-8", newline="\n",
        )
        _git(repo, "add", "README.md")
        proc = _git(repo, "commit", "-m", "governance frontmatter", check=False)
        assert proc.returncode == 0, f"hook wrongly blocked: {proc.stdout}{proc.stderr}"

    def test_status_only_stamp_is_caught(self, tmp_path):
        """Pins the `status:` key added for parity with personal-website. The
        stamper cannot actually emit this shape -- it writes `type:`
        unconditionally -- so nothing else would notice if the key were dropped
        from the guard's alternation."""
        repo = self._repo_with_hook(tmp_path, "fm_status")
        (repo / "README.md").write_text(
            "---\nstatus: active\n---\n\n# R\n", encoding="utf-8", newline="\n"
        )
        _git(repo, "add", "README.md")
        proc = _git(repo, "commit", "-m", "status-only stamp", check=False)
        assert proc.returncode != 0
        assert "README.md" in (proc.stdout + proc.stderr)

    def test_guard_covers_tracked_files_not_just_staged_ones(self, tmp_path):
        """The hook reads `git ls-files --cached`, not the diff, so a stamped file
        that is already TRACKED keeps failing every commit until it is cleaned --
        it does not sail through just because this commit did not touch it. That
        is deliberate (see the hook's header): re-adding an unchanged file with
        `git add -f` produces no diff, which a diff-based check would wave past."""
        repo = self._repo_with_hook(tmp_path, "fm_tracked")
        (repo / "README.md").write_text(self.STAMP, encoding="utf-8", newline="\n")
        _git(repo, "add", "README.md")
        _git(repo, "commit", "-q", "--no-verify", "-m", "stamp slipped in")
        # An unrelated commit must still be refused while the stamp is tracked.
        (repo / "unrelated.py").write_text("x = 1\n", encoding="utf-8", newline="\n")
        _git(repo, "add", "unrelated.py")
        proc = _git(repo, "commit", "-m", "unrelated change", check=False)
        assert proc.returncode != 0, "a tracked stamped file stopped being reported"
        assert "README.md" in (proc.stdout + proc.stderr)

    def test_hook_override_still_works(self, tmp_path):
        repo = self._repo_with_hook(tmp_path, "hookoverride")
        old = _commit(repo, "guarded.py", "PRE-FIX\n", "pre-fix")
        new = _commit(repo, "guarded.py", "FIXED\n", "the fix")
        _git(repo, "checkout", "-q", "-B", "master", old)
        _git(repo, "update-ref", "refs/heads/master", new)
        _git(repo, "add", "guarded.py")
        proc = _git(repo, "commit", "--no-verify", "-m", "deliberate", check=False)
        assert proc.returncode == 0, "documented --no-verify override is broken"


class TestScriptSurface:

    def test_script_exits_0_on_a_clean_repo(self, tmp_path):
        repo = _init(tmp_path, "cleanexit")
        _commit(repo, "f.py", "one\n", "a")
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT), str(repo)], capture_output=True, encoding="utf-8", errors="replace"
        )
        assert proc.returncode == 0
        assert "none" in proc.stdout

    def test_non_repository_argument_exits_2(self, tmp_path):
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT), str(tmp_path)], capture_output=True, encoding="utf-8", errors="replace"
        )
        assert proc.returncode == 2

    def test_default_repo_resolves_this_repository(self):
        """The no-argument path asks git for the toplevel rather than counting
        parent directories. Regression guard: a wrong parent depth would scan the
        wrong directory and report a confident, permanent 'nothing stranded'."""
        assert fsf.default_repo() == _REPO

    def test_runs_against_this_repository(self):
        """Smoke: the default (no-argument) path works on a real, large repo."""
        proc = subprocess.run(
            [sys.executable, str(_SCRIPT)], capture_output=True, encoding="utf-8", errors="replace", cwd=str(_REPO)
        )
        assert proc.returncode in (0, 1)
        assert "PASS A" in proc.stdout and "PASS B" in proc.stdout
