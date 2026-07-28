#!/usr/bin/env python3
"""Git `clean` filter — strip Obsidian-injected metadata from staged content.

This repository lives inside an Obsidian vault (`Documents/Personal Projects`), whose
maintenance script `<vault>/.obsidian/add_properties.py` stamps a YAML frontmatter block
(`project:` / `type:` / `authorship:` / `tags:`) into `CLAUDE.md`, `README.md` and
`docs/*.md`, and may append a trailing "## Related notes (Obsidian)" wiki-link section.
It runs from a Claude Code PostToolUse hook, *detached*, so a tracked file can change on
disk seconds after any edit, with no visible output. It also rewrites files as CRLF.

Those files are git-tracked, so the additions show up as spurious diffs and would put
vault metadata into the project's public history.

This filter lets the working tree KEEP the metadata (Obsidian needs it to index the
notes) while git stores the clean version. Wiring, via `.gitattributes`
(`filter=obsidian-strip`) plus per-clone local git config:

    git config filter.obsidian-strip.clean "python scripts/strip-obsidian-frontmatter.py"
    git config filter.obsidian-strip.smudge cat

`sh scripts/setup-clone.sh` sets both, along with `core.hooksPath`.

Design guarantees
-----------------
* **Idempotent** — running it on already-clean content is a no-op.
* **Conservative** — removes a LEADING frontmatter block only when it carries an Obsidian
  marker (a `project:` / `type:` / `authorship:` key, or a `project/` / `type/` tag), and
  a TRAILING block only when introduced by the literal "## Related notes (Obsidian)"
  heading. Any other frontmatter is legitimate content and is left alone.
* **Fail-safe** — on ANY error it passes the input through unchanged. A clean filter that
  raises would otherwise truncate the blob and silently commit an empty file.
* **EOL-normalizing** — the stamper writes CRLF; the repo stores LF. Without this the
  files stay perpetually "modified" against the index even once the frontmatter is gone.

Reads stdin, writes stdout. Never import this; git invokes it as a subprocess.
"""
import re
import sys

FOOTER_MARKER = "## Related notes (Obsidian)"

#: Keys / tag prefixes that identify the block as vault metadata rather than real content.
_OBSIDIAN_KEY = re.compile(r"(?m)^\s*(project|type|authorship)\s*:")
#: Keys the stamper OWNS and may remove. Anything else in the block is the
#: repo's own and is preserved — see the "key-selective" note below.
_OBSIDIAN_KEYS = frozenset({"project", "type", "status", "authorship"})
#: Tag families the stamper mirrors into `tags`. Other tags are the author's.
_OBSIDIAN_TAG_PREFIXES = ("project/", "type/", "authorship/")
_KEY_RE = re.compile(r"^([A-Za-z0-9_.\-]+)[ \t]*:")

# Key-selective since 2026-07-28: add_properties.py MERGES its keys into an
# existing frontmatter block (it fills in only what's missing), so a stamped
# block legitimately holds vault keys AND repo-owned keys. Dropping the whole
# block on sight of a `project:` marker silently destroyed the latter — in
# options-signal-engine it ate `last_reviewed:`/`review_period_days:` doc
# review-cadence governance out of two docs, invisibly.


def _entries(lines):
    """Group block lines into (key, [lines]) top-level entries.

    A top-level entry starts at column 0 with `key:`; indented lines and `- `
    list items belong to the entry above them.
    """
    out, key, buf = [], None, []
    for line in lines:
        m = _KEY_RE.match(line)
        if m and not line[:1].isspace():
            if key is not None or buf:
                out.append((key, buf))
            key, buf = m.group(1), [line]
        else:
            buf.append(line)
    if key is not None or buf:
        out.append((key, buf))
    return out


def _is_obsidian_tag(value: str) -> bool:
    return value.strip().strip("'\"").startswith(_OBSIDIAN_TAG_PREFIXES)


def _filter_tags(lines):
    """Drop the vault's mirrored tags, keep the author's. [] => drop the key."""
    head = lines[0]

    # Inline flow list:  tags: [a, b]
    m = re.match(r"^tags[ \t]*:[ \t]*\[(.*)\][ \t]*$", head)
    if m:
        items = [t for t in (x.strip() for x in m.group(1).split(",")) if t]
        kept = [t for t in items if not _is_obsidian_tag(t)]
        return ["tags: [" + ", ".join(kept) + "]"] if kept else []

    # Scalar:  tags: type/doc
    m = re.match(r"^tags[ \t]*:[ \t]*(\S.*)$", head)
    if m:
        return [] if _is_obsidian_tag(m.group(1)) else lines

    # Block list:  tags:\n- a\n- b
    kept = [
        ln for ln in lines[1:]
        if not (re.match(r"^[ \t]*-[ \t]*", ln) and _is_obsidian_tag(re.sub(r"^[ \t]*-[ \t]*", "", ln)))
    ]
    return [head] + kept if any(ln.strip() for ln in kept) else []


def strip_frontmatter(text: str) -> str:
    m = re.match(r"^---\r?\n(.*?)\r?\n---[ \t]*\r?\n", text, re.DOTALL)
    if not m:
        return text
    block = m.group(1)
    is_obsidian = (
        _OBSIDIAN_KEY.search(block) is not None
        or "project/" in block
        or "type/" in block
    )
    if not is_obsidian:
        return text  # some other, legitimate frontmatter — leave it alone
    rest = text[m.end():]

    kept = []
    for key, lines in _entries(block.split("\n")):
        if key in _OBSIDIAN_KEYS:
            continue
        if key == "tags":
            lines = _filter_tags(lines)
            if not lines:
                continue
        kept.extend(lines)
    while kept and not kept[-1].strip():
        kept.pop()

    if not kept:
        # Nothing but vault metadata — drop the block. The stamper writes
        # "---\n" + "\n" + body; drop the one blank separator line.
        return re.sub(r"^\r?\n", "", rest, count=1)
    return "---\n" + "\n".join(kept) + "\n---\n" + rest


def strip_footer(text: str) -> str:
    idx = text.rfind(FOOTER_MARKER)
    if idx == -1:
        return text
    head = text[:idx].rstrip()
    # Drop the horizontal rule the linker writes above the heading.
    if head.endswith("---"):
        head = head[:-3].rstrip()
    return head + "\n"


def strip(text: str) -> str:
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    return strip_footer(strip_frontmatter(text))


def main() -> None:
    data = sys.stdin.buffer.read()
    try:
        out = strip(data.decode("utf-8")).encode("utf-8")
    except Exception:
        out = data  # never fail closed — pass through unchanged
    sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
