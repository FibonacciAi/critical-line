"""Merge two independent extractions per paper into accepted / disputed claims.

Acceptance rule (the kernel's evidence + distinct-decider rule, applied to extraction):
  a paper's status is accepted only if both extractors' quotes appear verbatim in the paper's text
  and both extractors derive the same status. Otherwise the paper is disputed.
Status from hypothesis codes:
  settled      every needed code is RH, GRH_DIRICHLET or DEDEKIND_ABELIAN
  conditional  some needed code is outside that set (and known)
  unclear      a needed code is UNSPECIFIED
  none         no conditional result
"""
import json, re, glob
from pathlib import Path
from collections import Counter

D = Path(__file__).resolve().parent
COVERED = {"RH", "GRH_DIRICHLET", "DEDEKIND_ABELIAN"}


def norm(s):
    s = s.replace("ﬁ", "fi").replace("ﬂ", "fl")
    return re.sub(r"[^a-z0-9]+", "", s.lower())


def status(codes):
    codes = set(codes)
    if not codes:
        return "none"
    if "UNSPECIFIED" in codes:
        return "unclear"
    return "settled" if codes <= COVERED else "conditional"


def paper_status(rows):
    """A paper is settled only if every conditional result in it is settled."""
    st = [status(r.get("codes", [])) for r in rows]
    for s in ("unclear", "conditional", "settled"):
        if s in st:
            return s
    return "none"


OUT = "out"


def load(prefix):
    rows = []
    for f in sorted(glob.glob(str(D / OUT / f"{prefix}*.json"))):
        try:
            rows += json.load(open(f))
        except Exception as e:
            print("bad", f, e)
    by = {}
    for r in rows:
        by.setdefault(r.get("paper"), []).append(r)
    return by


def main(snipfile="pilot_snippets.json", result="reconciled.json"):
    snip = json.load(open(D / snipfile))
    full = {k: norm(open(D / "txt" / f"{k.replace('/', '_')}.txt", errors="ignore").read()) for k in snip}
    A, B = load("A"), load("B")
    out, qa = [], Counter()
    for k in snip:
        ra, rb = A.get(k, []), B.get(k, [])
        def qok(rows):
            ok = [bool(r.get("quote")) and norm(r["quote"]) in full[k] for r in rows if r.get("codes")]
            for x in ok:
                qa[x] += 1
            return all(ok)
        sa, sb = paper_status(ra), paper_status(rb)
        qA, qB = qok(ra), qok(rb)
        if not ra or not rb:
            dec = "missing"
        elif sa == sb and qA and qB:
            dec = "accepted"
        else:
            dec = "disputed"
        out.append({"paper": k, "id": snip[k]["id"], "title": snip[k]["title"], "A": sa, "B": sb,
                    "quotes_ok": [qA, qB], "decision": dec,
                    "status": sa if dec == "accepted" else None,
                    "codes_A": sorted({c for r in ra for c in r.get("codes", [])}),
                    "codes_B": sorted({c for r in rb for c in r.get("codes", [])}),
                    "results_A": ra, "results_B": rb})
    json.dump(out, open(D / result, "w"), indent=1)
    dec = Counter(o["decision"] for o in out)
    st = Counter(o["status"] for o in out if o["status"])
    print("papers", len(out), dict(dec))
    print("accepted statuses", dict(st))
    print("quote verification (True = verbatim in paper):", dict(qa))
    agree = sum(o["A"] == o["B"] for o in out if o["decision"] != "missing")
    print("status agreement A vs B:", agree, "/", sum(o["decision"] != "missing" for o in out))
    codesA = Counter(c for o in out for c in o["codes_A"]); codesB = Counter(c for o in out for c in o["codes_B"])
    print("codes A", dict(codesA)); print("codes B", dict(codesB))
    for o in out:
        if o["decision"] != "accepted":
            print(f"  {o['decision']:8s} {o['paper']:14s} A={o['A']:11s} B={o['B']:11s} q={o['quotes_ok']} {o['codes_A']} | {o['codes_B']}  {o['title'][:60]}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1:
        OUT = sys.argv[1]
        main(sys.argv[2], sys.argv[3])
    else:
        main()
