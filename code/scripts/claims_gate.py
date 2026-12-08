#!/usr/bin/env python3
"""claims_gate.py -- the build gate of PROJECT axion_composite (the author's rules E1 to E4).

WHAT IT ENFORCES
    E1  Every physics statement cites the identifier of a check.  In a Markdown document a
        statement is tagged, in its own sentence, with one of
            [C:ID]   computed: ID is a claim of the ledger with status "computed";
            [R:ID]   cited:    ID is a claim of the ledger with status "cited";
            [A:ID]   assumed:  ID is a claim of the ledger with status "assumed";
            [Def]    a definition (a convention, which can be chosen but not be wrong).
    E2  The ledger ledger/claims.csv lists every claim with exactly one of the three
        statuses computed, cited, assumed.
    E3  This program runs before every build (code/scripts/build_docs.sh) and FAILS (exit
        status 1) if
          (a) a tag names a claim that is not in the ledger, or whose status differs;
          (b) a computed claim names a check that no report in reports/ marks PASS;
          (c) a display equation ($$ ... $$) carries no tag in the three lines after it
              or in the paragraph just before it;
          (d) a sentence with a decimal number or a power of ten carries no tag (numbers
              typed by hand are not allowed; process records, front matter "gate: process",
              are exempt from this rule only);
    E4  (e) a sentence with a negative physics claim ("vanishes", "does not act", "does not
            couple", "is negligible", "is zero", "forbidden", ...) must carry a [C:ID] tag
            whose ledger entry lists at least two programming languages.

THE LEDGER (ledger/claims.csv), one row per claim, columns:
    claim_id   identifier used in the tags, e.g. ZG-ATTR
    status     computed | cited | assumed
    statement  the claim in one sentence
    check_ids  identifiers of the checks (separated by ';') that test exactly that statement
    languages  the languages of the programs that run those checks (separated by ';')
    programs   the programs (paths, separated by ';')
    reference  for a cited claim: the reference
    page       for a cited claim: the page, equation or section
    note       for an assumed claim: where the text states the assumption

THE REPORTS (reports/*.txt): every program writes lines
    CHECK <check_id> PASS <description>      or      CHECK <check_id> FAIL <description>

USAGE
    python3 code/scripts/claims_gate.py FILE.md [FILE.md ...]
    python3 code/scripts/claims_gate.py --ledger        # check the ledger alone
"""
import csv
import glob
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LEDGER = os.path.join(ROOT, "ledger", "claims.csv")
STATUS = {"C": "computed", "R": "cited", "A": "assumed"}
TAG_RE = re.compile(r"\[(C|R|A):([A-Za-z0-9_.\-]+)\]")
ANY_TAG_RE = re.compile(r"\[(?:C|R|A):[A-Za-z0-9_.\-]+\]|\[Def\]")
NEG_RE = re.compile(
    r"\b(vanish(es|ing)?|does not act|do not act|does not couple|do not couple|"
    r"negligible|is zero|are zero|equals zero|is forbidden|are forbidden|"
    r"no contribution|does not contribute|do not contribute|cannot condense)\b", re.I)
NUM_RE = re.compile(r"(?<![\w.])(\d+\.\d+(?:[eE][+-]?\d+)?|\d+[eE][+-]?\d+|10\^\{?-?\d+\}?)(?![\w.])")
NUM_EXEMPT_RE = re.compile(
    r"(Section|Sections|Theorem|Definition|Table|Figure|Eq\.|Eqs\.|equation|item|version|revision|v)\s*\(?\d+\.\d+",
    re.I)  # a label such as "Section 5.1" or "revision 5.1" is not a number of physics


def load_ledger():
    rows = {}
    if not os.path.exists(LEDGER):
        return rows
    with open(LEDGER, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows[r["claim_id"].strip()] = r
    return rows


def passed_checks():
    """All check identifiers that some report marks PASS (and none marks FAIL)."""
    ok, bad = set(), set()
    for path in glob.glob(os.path.join(ROOT, "reports", "**", "*.txt"), recursive=True):
        with open(path, encoding="utf-8", errors="replace") as f:
            for ln in f:
                m = re.match(r"\s*CHECK\s+(\S+)\s+(PASS|FAIL)\b", ln)
                if m:
                    (ok if m.group(2) == "PASS" else bad).add(m.group(1))
    return ok - bad, bad


def check_ledger(ledger, ok):
    errs = []
    for cid, r in ledger.items():
        st = r["status"].strip()
        if st not in STATUS.values():
            errs.append(f"ledger: claim {cid} has status '{st}' (allowed: computed, cited, assumed)")
        if st == "computed":
            checks = [c for c in r["check_ids"].split(";") if c.strip()]
            if not checks:
                errs.append(f"ledger: computed claim {cid} names no check")
            for c in checks:
                if c.strip() not in ok:
                    errs.append(f"ledger: claim {cid}: check {c.strip()} is not PASS in any report")
            if not r["programs"].strip():
                errs.append(f"ledger: computed claim {cid} names no program")
        if st == "cited" and not (r["reference"].strip() and r["page"].strip()):
            errs.append(f"ledger: cited claim {cid} needs a reference and a page")
        if st == "assumed" and not r["note"].strip():
            errs.append(f"ledger: assumed claim {cid} needs a note saying where the text states it")
    return errs


def sentences(paragraph):
    return re.split(r"(?<=[.?!])\s+(?=[A-Z\[(])", paragraph)


def check_doc(path, ledger, ok):
    errs = []
    with open(path, encoding="utf-8") as f:
        text = f.read()
    process = re.search(r"^gate:\s*process\s*$", text[:600], re.M) is not None
    lines = text.split("\n")
    clean, in_code = [], False
    for ln in lines:                      # fenced code blocks are not prose
        if ln.strip().startswith("```"):
            in_code = not in_code
            clean.append("")
            continue
        clean.append("" if in_code else ln)
    for n, ln in enumerate(clean, 1):     # (a), (b): tags
        for m in TAG_RE.finditer(ln):
            kind, cid = m.group(1), m.group(2)
            r = ledger.get(cid)
            if r is None:
                errs.append(f"{path}:{n}: tag [{kind}:{cid}] has no ledger entry")
            elif r["status"].strip() != STATUS[kind]:
                errs.append(f"{path}:{n}: tag [{kind}:{cid}] but the ledger status is {r['status']}")
            elif kind == "C":
                for c in r["check_ids"].split(";"):
                    if c.strip() and c.strip() not in ok:
                        errs.append(f"{path}:{n}: claim {cid}: check {c.strip()} not PASS")
    i = 0                                 # (c): display equations
    while i < len(clean):
        if clean[i].strip().startswith("$$"):
            start = i
            if not (len(clean[i].strip()) > 3 and clean[i].strip().endswith("$$")):
                i += 1
                while i < len(clean) and not clean[i].strip().endswith("$$"):
                    i += 1
            after = " ".join(clean[i + 1:i + 4])
            j, before = start - 1, []
            while j >= 0 and clean[j].strip():
                before.insert(0, clean[j])
                j -= 1
            if not (ANY_TAG_RE.search(after) or ANY_TAG_RE.search(" ".join(before))):
                errs.append(f"{path}:{start+1}: display equation without a tag ([C:..], [R:..], [A:..] or [Def])")
        i += 1
    paras, cur, in_math = [], [], False   # (d), (e): sentences
    for n, ln in enumerate(clean, 1):
        s = ln.strip()
        # A line that contains "$$" opens or closes a display equation; an odd number of "$$" on it
        # toggles the state.  (Before revision 3 the state was toggled only by a line that *began*
        # with "$$", so a display whose closing "$$" ended a line that began with other text left
        # the rest of the document in "math" and unchecked.)
        cnt = s.count("$$")
        if in_math or cnt:
            if cnt % 2 == 1:
                in_math = not in_math
            continue
        if not s or s.startswith("#") or s.startswith("|") or s.startswith("---") or (re.match(r"^\w+:\s", s) and n < 8):
            if cur:
                paras.append(cur)
            cur = []
            continue
        cur.append((n, s))
    if cur:
        paras.append(cur)
    for p in paras:
        text_p = " ".join(s for _, s in p)
        first = p[0][0]
        for sent in sentences(text_p):
            # words quoted between straight or typographic quotes are mentioned, not asserted
            if NEG_RE.search(re.sub(r'"[^"]*"|“[^”]*”', '', sent)):
                tags = TAG_RE.findall(sent)
                good = [cid for k, cid in tags if k == "C" and cid in ledger and
                        len([x for x in ledger[cid]["languages"].split(";") if x.strip()]) >= 2]
                if not good:
                    errs.append(f"{path}:~{first}: negative claim without a two-language computed check: "
                                f"'{sent[:110]}'")
            if not process:
                probe = NUM_EXEMPT_RE.sub("", sent)
                if NUM_RE.search(probe) and not ANY_TAG_RE.search(sent):
                    errs.append(f"{path}:~{first}: number without a tag: '{sent[:110]}'")
    return errs


def main(argv):
    ledger = load_ledger()
    ok, bad = passed_checks()
    errs = check_ledger(ledger, ok)
    for path in [a for a in argv if not a.startswith("--")]:
        errs += check_doc(path, ledger, ok)
    for e in errs:
        print("GATE:", e)
    print(f"claims gate: {len(ledger)} ledger entries, {len(ok)} checks PASS, {len(bad)} FAIL; "
          f"{len(errs)} problem(s)")
    return 1 if errs else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
