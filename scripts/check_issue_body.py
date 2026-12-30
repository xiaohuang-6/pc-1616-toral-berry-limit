"""Validate the GitHub issue body markdown before posting:
- exact 18 '### ' headers, zero nested '###', zero '#### ', zero '> ```math'
- balanced '$' / '$$'
- byte-exact 'Contributors', 'Confirmation', 'Credit consent' tail matching ref JSON
- optional HTTP 200 check on all pinned URLs (skipping orcid.org bot-403)
"""
from __future__ import annotations

import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as C  # noqa: E402
import check_hygiene as HYG  # noqa: E402

REF_TAIL_SECTIONS = ("### Contributors", "### Confirmation", "### Credit consent")


def extract_section(text: str, header: str) -> str:
    idx = text.index(header)
    rest = text[idx:]
    m = re.search(r"\n### ", rest[len(header):])
    if m:
        return rest[: len(header) + m.start()].rstrip("\n")
    return rest.rstrip("\n")


def check_url(url: str) -> tuple[int, str]:
    if "orcid.org" in url:
        return 0, "SKIPPED_BOT_403"
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "OpenRSI-Verifier/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            return resp.status, "OK"
    except urllib.error.HTTPError as e:
        if e.code in (403, 405):
            # Retry with GET (some servers block HEAD).
            req2 = urllib.request.Request(url, method="GET", headers={"User-Agent": "OpenRSI-Verifier/1.0"})
            try:
                with urllib.request.urlopen(req2, timeout=15) as resp2:
                    return resp2.status, "OK_GET"
            except urllib.error.HTTPError as e2:
                return e2.code, f"HTTP_{e2.code}"
        return e.code, f"HTTP_{e.code}"
    except Exception as exc:
        return -1, str(exc)


def main() -> None:
    body_path = Path(sys.argv[1])
    ref_json = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    do_http = "--http" in sys.argv[3:]

    HYG.check_markdown_math(body_path, is_issue_body=True)
    body = body_path.read_text(encoding="utf-8")

    # Verify exact 18 headers in canonical order.
    headers = [l for l in body.splitlines() if l.startswith("### ")]
    expected_headers = [
        "### Problem",
        "### Which open part does this address?",
        "### Earlier submissions this builds on",
        "### Result",
        "### Claim",
        "### Checker verdict",
        "### Materials",
        "### AI trajectory",
        "### Sources used",
        "### Tools used",
        "### AI models and settings",
        "### Harness",
        "### Approximate AI working time",
        "### Tokens or cost",
        "### Contributors",
        "### Notes",
        "### Confirmation",
        "### Credit consent",
    ]
    C.require(headers == expected_headers, f"Header mismatch:\nGOT: {headers}\nEXP: {expected_headers}")

    if ref_json is not None and ref_json.exists():
        ref_body = json.loads(ref_json.read_text(encoding="utf-8"))["body"]
        for hdr in REF_TAIL_SECTIONS:
            got_sec = extract_section(body, hdr)
            exp_sec = extract_section(ref_body, hdr)
            C.require(got_sec == exp_sec, f"Byte-exact mismatch in {hdr}:\nGOT: {got_sec!r}\nEXP: {exp_sec!r}")
        print("TAIL_BYTE_EXACT=PASS (Contributors, Confirmation, Credit consent)")

    if do_http:
        urls = sorted(set(re.findall(r"https?://[^\s\)\]>]+", body)))
        urls = [u.rstrip(".,;:") for u in urls]
        for u in urls:
            code, msg = check_url(u)
            print(f"URL {code:3d} {msg:15s} {u}")
            if "orcid.org" not in u:
                C.require(code == 200, f"URL did not return HTTP 200: {u} -> {code} {msg}")
        print(f"HTTP_CHECK=PASS ({len(urls)} URLs)")

    print("ISSUE_BODY_VALIDATION=PASS")


if __name__ == "__main__":
    main()
