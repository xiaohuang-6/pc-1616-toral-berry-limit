"""Hygiene, leak, bytecode, and Markdown math/header validator for PC-1616."""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as C  # noqa: E402

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"\bxhuang6\b",
    r"\blogin0\d\b",
    r"\bnid0\d+",
    r"\bm5446\b",
    r"answer_keys/",
    r"\bgho_[A-Za-z0-9]+",
    r"\bghp_[A-Za-z0-9]+",
    r"sk-[A-Za-z0-9]{20,}",
]

FORBIDDEN_EXTS = {".pdf", ".tex", ".pyc", ".pyo"}


def check_repo_hygiene(root: Path) -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root)
        if ".git" in rel.parts:
            continue
        if p.is_file():
            if p.suffix in (".pyc", ".pyo"):
                pyc_count += 1
            if p.suffix in FORBIDDEN_EXTS:
                raise AssertionError(f"Forbidden file type in repo: {rel}")
            if p.name == "crosscheck_bin":
                continue
            if rel.name == "check_hygiene.py":
                continue
            try:
                txt = p.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            for pat in LEAK_PATTERNS:
                if re.search(pat, txt):
                    sys.stderr.write(f"LEAK HIT [{pat}] in {rel}\n")
                    leak_hits += 1
    C.require(pyc_count == 0, f"PYC_COUNT={pyc_count}")
    C.require(leak_hits == 0, f"LEAK_HITS={leak_hits}")
    return pyc_count, leak_hits


def check_markdown_math(md_path: Path, is_issue_body: bool = False) -> None:
    txt = md_path.read_text(encoding="utf-8")
    # Strip fenced code blocks before checking $ / $$.
    lines = txt.splitlines()
    in_fence = False
    clean_lines: list[str] = []
    for line in lines:
        if line.strip().startswith("```"):
            if line.strip().startswith("> ```"):
                raise AssertionError(f"Forbidden blockquote math fence in {md_path.name}: {line}")
            in_fence = not in_fence
            continue
        if re.match(r"^\s*>\s*```math", line):
            raise AssertionError(f"Forbidden > ```math in {md_path.name}")
        if not in_fence:
            clean_lines.append(line)
    C.require(not in_fence, f"Unclosed code fence in {md_path.name}")
    body = "\n".join(clean_lines)
    # Count $$ display delimiters and single $ inline delimiters (ignoring escaped \$ and backtick spans).
    no_code = re.sub(r"`[^`\n]*`", "", body)
    no_esc = no_code.replace(r"\$", "")
    dd_count = no_esc.count("$$")
    C.require(dd_count % 2 == 0, f"Unbalanced $$ in {md_path.name}: {dd_count}")
    rem = no_esc.replace("$$", "")
    s_count = rem.count("$")
    C.require(s_count % 2 == 0, f"Unbalanced $ in {md_path.name}: {s_count}")
    if is_issue_body:
        h3 = [l for l in clean_lines if l.startswith("### ")]
        h4 = [l for l in clean_lines if l.startswith("#### ")]
        C.require(len(h3) == 18, f"Expected exact 18 '### ' headers, got {len(h3)}")
        C.require(len(h4) == 0, f"Forbidden '#### ' headers in issue body: {len(h4)}")
        # Also verify no nested ### (e.g. ' ### ' or '> ###').
        nested = [l for l in clean_lines if re.match(r"^(\s+|>\s*)###", l)]
        C.require(len(nested) == 0, f"Nested ### headers found: {nested}")


def main() -> None:
    pyc_count, leak_hits = check_repo_hygiene(C.REPO_ROOT)
    for md in sorted(C.REPO_ROOT.glob("*.md")):
        check_markdown_math(md, is_issue_body=False)
    print(f"HYGIENE PASS: PYC_COUNT={pyc_count} LEAK_HITS={leak_hits}")


if __name__ == "__main__":
    main()
