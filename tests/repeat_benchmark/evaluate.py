#!/usr/bin/env python3
"""Evaluate ProGenFixer output on the simulated repeat benchmark.

Usage:
  evaluate.py BENCH_DIR VCF [--fasta CORRECTED.fa] [--json OUT.json]

VCF evaluation: truth (truth.tsv) and calls are normalised against ref.fa
(trim + left-align) and matched exactly. Records whose FILTER is not PASS
are reported separately as "flagged" and do not count as calls.

FASTA evaluation (needs minimap2): the corrected genome is aligned to
truth.fa and every remaining difference is attributed either to a truth
variant (within 10 bp of its truth-genome position) or counted as an
introduced error.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict, OrderedDict


def read_fasta(path):
    seqs, name, buf = OrderedDict(), None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.upper())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def normalize(seq, pos, ref, alt):
    changed = True
    while changed:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt, changed = ref[:-1], alt[:-1], True
        if (not ref or not alt) and pos > 1:
            b = seq[pos - 2]
            ref, alt, pos, changed = b + ref, b + alt, pos - 1, True
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def load_truth(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c, p, r, a, cat = line.rstrip("\n").split("\t")
            out.append((c, int(p), r, a, cat))
    return out


def load_vcf(path):
    calls = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            calls.append({"chrom": f[0], "pos": int(f[1]), "ref": f[3], "alt": f[4],
                          "filter": f[6], "info": info})
    return calls


def parse_cs_diffs(cs, tstart):
    """Yield target positions (0-based) of differences from a long/short cs string."""
    t = tstart
    for op, val in re.findall(r"([:=*+\-~])([A-Za-z0-9]+)", cs):
        if op == ":":
            t += int(val)
        elif op == "=":
            t += len(val)
        elif op == "*":
            yield t, "sub"
            t += 1
        elif op == "+":
            yield t, "ins"
        elif op == "-":
            yield t, "del"
            t += len(val)


def fasta_eval(bench, fasta, truth):
    if shutil.which("minimap2") is None:
        return None
    truth_fa = os.path.join(bench, "truth.fa")
    res = subprocess.run(["minimap2", "-cx", "asm5", "--cs", "-t", "2", truth_fa, fasta],
                         capture_output=True, text=True, check=True)
    diffs = []
    covered = 0
    for line in res.stdout.splitlines():
        f = line.split("\t")
        tags = {x[:2]: x[5:] for x in f[12:]}
        if tags.get("tp") != "P":
            continue
        tstart, tend = int(f[7]), int(f[8])
        covered += tend - tstart
        diffs.extend(parse_cs_diffs(tags["cs"], tstart))
    # map truth variants from R coords to T coords
    tpos = []
    shift = 0
    for c, p, r, a, cat in truth:
        tpos.append((p - 1 + shift, cat))
        shift += len(a) - len(r)
    remaining = defaultdict(int)
    hit_diff = set()
    for tp, cat in tpos:
        near = [i for i, (d, _) in enumerate(diffs) if abs(d - tp) <= 10]
        if near:
            remaining[cat] += 1
            hit_diff.update(near)
    introduced = len(diffs) - len(hit_diff)
    return {"aligned_truth_bases": covered, "total_diffs": len(diffs),
            "remaining_by_category": dict(remaining), "introduced_errors": introduced}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bench")
    ap.add_argument("vcf")
    ap.add_argument("--fasta")
    ap.add_argument("--json")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    ref = read_fasta(os.path.join(args.bench, "ref.fa"))
    truth = load_truth(os.path.join(args.bench, "truth.tsv"))
    calls = load_vcf(args.vcf)

    tkey = {}
    for c, p, r, a, cat in truth:
        tkey[(c,) + normalize(ref[c], p, r, a)] = cat

    cats = OrderedDict()
    for _, _, _, _, cat in truth:
        cats.setdefault(cat, {"n": 0, "tp": 0, "flagged": 0})
        cats[cat]["n"] += 1

    fp, flagged_fp = [], 0
    seen = set()
    for cl in calls:
        key = (cl["chrom"],) + normalize(ref[cl["chrom"]], cl["pos"], cl["ref"], cl["alt"])
        passed = cl["filter"] in ("PASS", ".")
        if key in tkey:
            if key in seen:
                continue
            if passed:
                cats[tkey[key]]["tp"] += 1
                seen.add(key)
            else:
                cats[tkey[key]]["flagged"] += 1
        else:
            if passed:
                fp.append(cl)
            else:
                flagged_fp += 1

    total_n = sum(v["n"] for v in cats.values())
    total_tp = sum(v["tp"] for v in cats.values())
    out = {"categories": cats, "total": total_n, "tp": total_tp, "fp": len(fp),
           "flagged_fp": flagged_fp,
           "fp_records": ["%s:%d %s>%s %s" % (c["chrom"], c["pos"], c["ref"][:20], c["alt"][:20],
                                               c["info"].get("SOURCE", "")) for c in fp]}
    if args.fasta:
        out["fasta"] = fasta_eval(args.bench, args.fasta, truth)

    if not args.quiet:
        print("%-18s %5s %5s %8s" % ("category", "truth", "TP", "flagged"))
        for cat, v in cats.items():
            print("%-18s %5d %5d %8d" % (cat, v["n"], v["tp"], v["flagged"]))
        print("%-18s %5d %5d" % ("TOTAL", total_n, total_tp))
        print("false positives (PASS): %d   flagged non-truth: %d" % (len(fp), flagged_fp))
        for r in out["fp_records"][:20]:
            print("   FP", r)
        if args.fasta and out["fasta"]:
            fe = out["fasta"]
            print("corrected FASTA vs truth: %d differences remain; introduced errors: %d"
                  % (fe["total_diffs"], fe["introduced_errors"]))
            print("   remaining by category:", fe["remaining_by_category"])
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
