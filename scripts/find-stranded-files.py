#!/usr/bin/env python3
"""find-stranded-files.py -- detect files stranded by a ref-only branch move.

Moving a CHECKED-OUT branch with `git update-ref` (rather than checkout / merge /
reset) rewrites the ref while leaving the working tree AND index untouched. Every
file that differs between the old and new commit then keeps its OLD content while
HEAD claims the new one. Those files show up as ordinary ` M` modifications,
indistinguishable from hand edits, and every later operation faithfully preserves
the stale bytes -- a rebase autostash carries them straight through.

It is a silent, invisible-to-`git status` way to lose a committed change. Observed
2026-07-24 in the sibling repo options-signal-engine: reconciling a concurrent-push
divergence moved `master` with `update-ref`, and a test file kept its pre-fix bytes
while HEAD carried the fix. It survived two days and a full-suite run (which read
the stale working copy, not the committed one) before a review caught the phantom
diff. Nothing ever "wrote" the stale bytes, which is why looking for a culprit edit
finds nothing.

Two independent checks:

  PASS A (informational) -- reflog entries with an EMPTY message. Among the
    branch-moving operations only `update-ref` leaves one; `reset --hard`,
    `reset --soft` and `branch -f` all write "reset: moving to <sha>". A hit is
    evidence the operation was used at some point; it does not mean anything is
    still stranded (the strand may since have been fixed).

  PASS B (the actual finding) -- a modified file whose working content is
    BYTE-IDENTICAL to an EARLIER commit's version of itself. A genuine edit
    essentially never reproduces a historical blob exactly; a stranded file always
    does. This is what drives the exit code.

Comparison uses `git diff <commit> -- <file>`, never `git hash-object`, so clean
filters are applied exactly as git applies them on commit. This matters here: the
`obsidian-strip` filter (see scripts/strip-obsidian-frontmatter.py) rewrites every
tracked markdown blob, and a raw-bytes comparison would report a false positive on
each one.

Usage:
  python scripts/find-stranded-files.py [<repo> ...] [--depth N]

  With no <repo>, scans the repository containing this script. Stdlib only.

Exit codes:
  0  no stranded files (PASS A hits alone do not fail)
  1  at least one stranded file found
  2  usage error / no scannable repository
"""

from __future__ import annotations

import argparse
import datetime
import pathlib
import re
import subprocess
import sys

try:  # Windows consoles default to cp1252 and would die on non-ASCII output.
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except (AttributeError, ValueError):
    pass

DEFAULT_DEPTH = 40


def git(repo, *args) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", "-C", str(repo), *args],
        capture_output=True,
        encoding="utf-8",
        errors="replace",
    )


def is_repo(repo) -> bool:
    return git(repo, "rev-parse", "--git-dir").returncode == 0


def default_repo() -> pathlib.Path | None:
    """The repository containing this script, resolved by asking git rather than
    by counting parent directories.

    `parents[1]` is correct while this file sits at scripts/, but it silently
    scans the wrong directory the moment the script moves -- and "wrong directory"
    for this tool means a confident, permanent "nothing stranded". The sibling
    copy in personal-website lives two levels down under .claude/scripts/, which
    is what surfaced the fragility; both copies now resolve the same way.
    """
    here = pathlib.Path(__file__).resolve().parent
    result = git(here, "rev-parse", "--show-toplevel")
    if result.returncode != 0:
        return None
    top = (result.stdout or "").strip()
    return pathlib.Path(top) if top else None


def modified_files(repo) -> list[str]:
    """Tracked paths with modifications. Excludes untracked, renames and deletions."""
    out = []
    for line in (git(repo, "status", "--porcelain").stdout or "").splitlines():
        if len(line) < 4:
            continue
        xy, path = line[:2], line[3:].strip()
        if xy.strip() in ("", "??", "!!") or "?" in xy or "D" in xy or xy.startswith("R"):
            continue
        if path.startswith('"'):  # git quotes paths with odd characters
            path = path[1:-1]
        out.append(path)
    return out


def diff_empty(repo, commit, path) -> bool:
    """True when the working-tree file equals `commit`'s version, filters applied."""
    return git(repo, "diff", "--quiet", commit, "--", path).returncode == 0


def scan_stranded(repo, depth=DEFAULT_DEPTH) -> list[dict]:
    """Modified files whose content matches an earlier revision of themselves."""
    hits = []
    for path in modified_files(repo):
        if diff_empty(repo, "HEAD", path):
            continue  # phantom ` M` -- stat churn, not content (e.g. the vault stamper)
        history = (git(repo, "log", f"-{depth}", "--format=%H", "--", path).stdout or "").split()
        for distance, commit in enumerate(history):
            if distance == 0:
                continue  # HEAD's own version of this file
            if diff_empty(repo, commit, path):
                desc = git(repo, "log", "-1", "--format=%h %ad %s", "--date=short", commit).stdout.strip()
                hits.append({"path": path, "distance": distance, "commit": commit, "desc": desc})
                break
    return hits


def staged_files(repo) -> list[str]:
    """Paths with staged content changes -- exactly what this commit would record."""
    out = (git(repo, "diff", "--cached", "--name-only", "--diff-filter=ACM").stdout or "")
    return [p for p in out.splitlines() if p.strip()]


def staged_blob(repo, path) -> str | None:
    r = git(repo, "rev-parse", f":{path}")
    return (r.stdout or "").strip() if r.returncode == 0 else None


def history_blobs(repo, path, depth) -> list[tuple[str, str]]:
    """[(commit, blob)] for the last `depth` revisions of `path`, newest first.

    One `git log --raw` call rather than a rev-parse per commit -- this runs in a
    pre-commit hook, where process spawns dominate the cost on Windows.
    """
    r = git(repo, "log", f"-{depth}", "--format=commit %H", "--raw", "--no-abbrev",
            "--no-renames", "--", path)
    pairs, commit = [], None
    for line in (r.stdout or "").splitlines():
        if line.startswith("commit "):
            commit = line.split()[1]
        elif line.startswith(":") and commit:
            fields = line.split()
            if len(fields) >= 4:
                pairs.append((commit, fields[3]))  # post-image blob
    return pairs


def scan_stranded_staged(repo, depth=DEFAULT_DEPTH) -> list[dict]:
    """Staged content byte-identical to an EARLIER revision of the same file.

    Blob-hash comparison is exact here, and needs no `git diff`: the index already
    holds post-clean-filter content (filters run on `git add`), and so does every
    committed blob. Both sides are therefore in the same representation -- the
    filter caveat that forces `git diff` in the working-tree scan does not apply.
    """
    hits = []
    for path in staged_files(repo):
        blob = staged_blob(repo, path)
        if blob is None:
            continue
        for distance, (commit, old) in enumerate(history_blobs(repo, path, depth)):
            if distance == 0:
                continue  # HEAD's own version; staged content already differs from it
            if old == blob:
                desc = git(repo, "log", "-1", "--format=%h %ad %s", "--date=short", commit).stdout.strip()
                hits.append({"path": path, "distance": distance, "commit": commit, "desc": desc})
                break
    return hits


def scan_empty_reflogs(repo) -> list[dict]:
    """Reflog entries written with no message -- the `update-ref` signature."""
    raw = (git(repo, "rev-parse", "--git-dir").stdout or "").strip()
    if not raw:
        return []
    gitdir = pathlib.Path(raw)
    if not gitdir.is_absolute():
        gitdir = pathlib.Path(repo) / gitdir
    logs = gitdir / "logs"
    if not logs.is_dir():
        return []
    found = []
    for path in [logs / "HEAD", *(logs / "refs" / "heads").rglob("*")]:
        if not path.is_file():
            continue
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if "\t" in line or not line.strip():
                continue  # a message is present -> not update-ref
            stamp = re.search(r"> (\d{10}) ", line)
            when = (
                datetime.datetime.fromtimestamp(int(stamp.group(1))).strftime("%Y-%m-%d %H:%M:%S")
                if stamp
                else "?"
            )
            parts = line.split()
            try:
                ref = path.relative_to(logs).as_posix()
            except ValueError:
                ref = path.name
            found.append({"when": when, "old": parts[0][:8], "new": parts[1][:8], "ref": ref})
    return sorted(found, key=lambda e: e["when"])


def _staged_mode(repos, depth) -> int:
    """Pre-commit hook mode: staged content only, and SILENT when nothing is wrong.

    Reflog history (PASS A) is deliberately not reported here -- it describes past
    events, which is noise on every commit and would train people to ignore this.
    """
    hits = [(repo, h) for repo in repos for h in scan_stranded_staged(repo, depth)]
    if not hits:
        return 0
    print("\npre-commit: staged content matches an OLDER revision of the same file.\n")
    for _repo, h in hits:
        print(f"  {h['path']}")
        print(f"      -> identical to {h['desc']}  ({h['distance']} revision(s) back)")
    print("\nCommitting this would silently revert those files. The usual cause is a")
    print("branch ref moved with `git update-ref` while checked out: the ref advances")
    print("but the working tree does not, so the stale content looks like a normal edit.")
    print("\nIf you did not intend to revert them:")
    print("    git restore --staged --worktree <file>   # take HEAD's version back\n")
    print("If the revert IS intentional, the content is genuinely older and this is")
    print("just telling you so -- override with: git commit --no-verify\n")
    return 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Detect files stranded by a ref-only branch move.")
    ap.add_argument("repos", nargs="*", help="repositories to scan (default: this script's repo)")
    ap.add_argument("--depth", type=int, default=DEFAULT_DEPTH,
                    help=f"revisions of each file to check back through (default {DEFAULT_DEPTH})")
    ap.add_argument("--staged", action="store_true",
                    help="check STAGED content only, silent when clean (pre-commit hook mode)")
    args = ap.parse_args()

    if args.repos:
        candidates = [pathlib.Path(r) for r in args.repos]
    else:
        own = default_repo()
        candidates = [own] if own else []
    repos = [r for r in candidates if r is not None and is_repo(r)]
    if not repos:
        print("error: no git repository to scan", file=sys.stderr)
        return 2

    if args.staged:
        return _staged_mode(repos, args.depth)

    print("PASS A - empty-message reflog entries (the `update-ref` signature)")
    any_reflog = False
    for repo in repos:
        entries = scan_empty_reflogs(repo)
        if entries:
            any_reflog = True
            print(f"\n  {repo.name}: {len(entries)} entr{'y' if len(entries) == 1 else 'ies'}")
            for e in entries[-8:]:
                print(f"    {e['when']}  {e['old']}->{e['new']}  [{e['ref']}]")
    if not any_reflog:
        print("  none - no branch ref has been moved by a bare update-ref")

    print("\nPASS B - modified files byte-identical to an EARLIER commit (STRANDED)")
    stranded = 0
    for repo in repos:
        hits = scan_stranded(repo, args.depth)
        if hits:
            print(f"\n  {repo.name}:")
            for h in hits:
                stranded += 1
                print(f"    !! {h['path']}")
                print(f"       working copy == version at {h['desc']}  ({h['distance']} revision(s) back)")
    if not stranded:
        print("  none - every modified file's content is unique to the working tree")
        return 0

    print(f"\n{stranded} stranded file(s). To resolve, confirm no session owns the edit, then")
    print("`git restore <path>` -- the stale content is already in history, nothing is lost.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
