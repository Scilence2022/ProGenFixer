#!/usr/bin/env python3
"""Simulate a repeat-rich prokaryotic-like genome benchmark for ProGenFixer.

Outputs (in OUTDIR):
  ref.fa          reference given to ProGenFixer (R)
  truth.fa        true sample genome the reads come from (T)
  reads_1.fq      paired-end reads, mate 1
  reads_2.fq      paired-end reads, mate 2
  truth.tsv       expected R->T differences with categories
  repeats.tsv     repeat-copy coordinates in R

Categories in truth.tsv:
  unique_snp / unique_indel         controls in single-copy sequence
  rep1_snp / rep1_indel             sample variant in ONE copy of an
                                    identical multi-copy repeat
  repm_snp                          sample variant in m of n copies (1<m<n)
  repall_snp                        sample variant in ALL copies
  repdiv_snp                        sample variant in one copy of a
                                    divergent (paralogous) repeat
  repshort_snp                      sample variant in one copy of a repeat
                                    shorter than the read length
  referr_snp / referr_indel         reference error in one repeat copy
                                    (reads carry the shared repeat allele)
  tandem_exp / tandem_con           +/- one unit in a tandem repeat
  homopolymer_ins / homopolymer_del +/- one base in a homopolymer run

All randomness is seeded, so the benchmark is deterministic.
"""

import argparse
import os
import random

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate_base(rng, b):
    return rng.choice([x for x in "ACGT" if x != b])


def diverge(rng, seq, rate):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = mutate_base(rng, s[i])
    return "".join(s)


def build(args):
    rng = random.Random(args.seed)
    L = args.length

    # ---- repeat families -------------------------------------------------
    fam = {}
    fam["A"] = {"seq": rand_seq(rng, 3000), "orient": "++-+-"}   # rRNA-operon-like, 5 copies
    fam["B"] = {"seq": rand_seq(rng, 1300), "orient": "+-+"}     # IS-like, 3 copies
    fam["C"] = {"seq": rand_seq(rng, 1200), "orient": "++"}      # paralogs, diverged
    fam["S"] = {"seq": rand_seq(rng, 120), "orient": "+-++"}     # short repeat < read length

    # Copy sequences (forward orientation of the element)
    for name, f in fam.items():
        copies = []
        for ci, _ in enumerate(f["orient"]):
            s = f["seq"]
            if name == "C" and ci == 1:
                s = diverge(rng, s, 0.015)
            copies.append(s)
        f["copies"] = copies

    # ---- tandem repeats / homopolymers -----------------------------------
    tandems = []
    for unit_len, n_units in [(7, 12), (11, 8), (5, 15), (13, 6)]:
        unit = rand_seq(rng, unit_len)
        tandems.append({"unit": unit, "n": n_units})
    homos = [{"base": b, "n": n} for b, n in [("A", 9), ("T", 8), ("C", 7), ("G", 10)]]

    # ---- lay out the base genome G ---------------------------------------
    # Each element: (kind, payload). Backbone random segments between them.
    elements = []
    for name, f in fam.items():
        for ci, o in enumerate(f["orient"]):
            elements.append(("rep", name, ci, o))
    for ti in range(len(tandems)):
        elements.append(("tandem", ti))
    for hi in range(len(homos)):
        elements.append(("homo", hi))
    rng.shuffle(elements)

    n_gaps = len(elements) + 1
    insert_len = sum(len(fam[e[1]]["seq"]) for e in elements if e[0] == "rep")
    insert_len += sum(len(t["unit"]) * t["n"] for t in tandems)
    insert_len += sum(h["n"] for h in homos)
    backbone_total = L - insert_len
    gap = backbone_total // n_gaps

    G = []
    pos = 0
    rep_coords = []      # (family, copy, orient, start0, end0) in G
    tandem_coords = []   # (idx, start0, unit, n)
    homo_coords = []     # (idx, start0, base, n)
    unique_spans = []    # backbone spans for unique variants

    def add_backbone(n):
        nonlocal pos
        s = rand_seq(rng, n)
        # avoid accidental homopolymers >= 6 at backbone so homopolymer tests stay clean
        G.append(s)
        unique_spans.append((pos, pos + n))
        pos += n

    for e in elements:
        add_backbone(gap)
        if e[0] == "rep":
            _, name, ci, o = e
            s = fam[name]["copies"][ci]
            if o == "-":
                s = revcomp(s)
            rep_coords.append((name, ci, o, pos, pos + len(s)))
            G.append(s)
            pos += len(s)
        elif e[0] == "tandem":
            t = tandems[e[1]]
            s = t["unit"] * t["n"]
            tandem_coords.append((e[1], pos, t["unit"], t["n"]))
            G.append(s)
            pos += len(s)
        else:
            h = homos[e[1]]
            # flank with bases that differ from the homopolymer base
            s = h["base"] * h["n"]
            tandem_left = G[-1]
            if tandem_left[-1] == h["base"]:
                G[-1] = tandem_left[:-1] + mutate_base(rng, h["base"])
            homo_coords.append((e[1], pos, h["base"], h["n"]))
            G.append(s)
            pos += len(s)
    add_backbone(L - pos if L - pos > gap else gap)
    G = "".join(G)
    # make sure the base right after each homopolymer differs from it
    Gl = list(G)
    for _, s0, b, n in homo_coords:
        if Gl[s0 + n] == b:
            Gl[s0 + n] = mutate_base(rng, b)
        if Gl[s0 - 1] == b:
            Gl[s0 - 1] = mutate_base(rng, b)
    G = "".join(Gl)

    # ---- edits ------------------------------------------------------------
    # Each edit: (g_pos0, g_ref, new_seq, target, category)
    #   target = "T": sample variant (applied to truth genome)
    #   target = "R": reference error (applied to reference genome)
    edits = []

    def rep_gpos(name, ci, off):
        for (n, c, o, s, e) in rep_coords:
            if n == name and c == ci:
                if o == "+":
                    return s + off, o
                return s + (e - s) - 1 - off, o
        raise KeyError((name, ci))

    def snp_in_copy(name, ci, off, cat, target="T", alt_elem=None):
        g, o = rep_gpos(name, ci, off)
        ref_b = G[g]
        if alt_elem is None:
            elem_b = ref_b if o == "+" else revcomp(ref_b)
            alt_elem = mutate_base(rng, elem_b)
        alt_b = alt_elem if o == "+" else revcomp(alt_elem)
        edits.append((g, ref_b, alt_b, target, cat))
        return alt_elem

    # single-copy sample SNPs in identical 5-copy family A at various depths
    for ci, off in [(0, 15), (1, 70), (2, 240), (3, 800), (4, 1500), (1, 2100), (2, 2900)]:
        snp_in_copy("A", ci, off, "rep1_snp")
    # family B (3 copies)
    for ci, off in [(0, 45), (1, 650), (2, 1100)]:
        snp_in_copy("B", ci, off, "rep1_snp")
    # single-copy indels in + oriented copies
    for name, ci, off, kind in [("A", 0, 1000, "del1"), ("A", 3, 2300, "ins2"), ("B", 2, 400, "ins1")]:
        g, o = rep_gpos(name, ci, off)
        assert o == "+"
        if kind == "del1":
            edits.append((g, G[g:g + 2], G[g], "T", "rep1_indel"))
        elif kind == "ins2":
            edits.append((g, G[g], G[g] + rand_seq(rng, 2), "T", "rep1_indel"))
        else:
            edits.append((g, G[g], G[g] + rand_seq(rng, 1), "T", "rep1_indel"))
    # m-of-n copies
    a = snp_in_copy("A", 0, 2500, "repm_snp")
    snp_in_copy("A", 2, 2500, "repm_snp", alt_elem=a)
    b = snp_in_copy("B", 0, 900, "repm_snp")
    snp_in_copy("B", 1, 900, "repm_snp", alt_elem=b)
    # all copies
    a = snp_in_copy("A", 0, 2700, "repall_snp")
    for ci in range(1, 5):
        snp_in_copy("A", ci, 2700, "repall_snp", alt_elem=a)
    # divergent paralogs (copy-specific k-mers exist nearby)
    for ci, off in [(0, 300), (1, 760)]:
        snp_in_copy("C", ci, off, "repdiv_snp")
    # short repeat (< read length)
    for ci, off in [(0, 60), (2, 30)]:
        snp_in_copy("S", ci, off, "repshort_snp")
    # reference errors in a single repeat copy (reads carry repeat allele)
    for name, ci, off in [("A", 1, 1200), ("A", 4, 2600), ("B", 1, 200)]:
        snp_in_copy(name, ci, off, "referr_snp", target="R")
    g, o = rep_gpos("A", 3, 1800)
    edits.append((g, G[g], G[g] + rand_seq(rng, 1), "R", "referr_indel"))

    # tandem repeats: expansions / contractions in sample
    for (ti, s0, unit, n), kind in zip(tandem_coords, ["exp", "con", "exp", "con"]):
        if kind == "exp":
            # insert one full unit in front of the array: U^n -> U^(n+1)
            edits.append((s0 - 1, G[s0 - 1], G[s0 - 1] + unit, "T", "tandem_exp"))
        else:
            edits.append((s0, G[s0:s0 + len(unit) + 1], G[s0], "T", "tandem_con"))
    # homopolymers: +/- one base in sample
    for (hi, s0, b, n), kind in zip(homo_coords, ["ins", "del", "ins", "del"]):
        if kind == "ins":
            edits.append((s0, G[s0], G[s0] + b, "T", "homopolymer_ins"))
        else:
            edits.append((s0, G[s0:s0 + 2], G[s0], "T", "homopolymer_del"))

    # unique controls
    used = set()
    for e in edits:
        for x in range(e[0] - 300, e[0] + 300):
            used.add(x)
    n_snp, n_indel = 0, 0
    spans = [sp for sp in unique_spans if sp[1] - sp[0] > 600]
    attempts = 0
    while n_snp < 30 or n_indel < 10:
        attempts += 1
        if not spans or attempts > 200000:
            raise SystemExit("genome too short to place the unique control variants; "
                             "use --length 120000 or more")
        sp = rng.choice(spans)
        g = rng.randrange(sp[0] + 200, sp[1] - 200)
        if any(x in used for x in (g - 300, g, g + 300)):
            continue
        for x in range(g - 300, g + 300):
            used.add(x)
        if n_snp < 30:
            edits.append((g, G[g], mutate_base(rng, G[g]), "T", "unique_snp"))
            n_snp += 1
        else:
            if n_indel % 2 == 0:
                edits.append((g, G[g:g + 2], G[g], "T", "unique_indel"))
            else:
                edits.append((g, G[g], G[g] + rand_seq(rng, 1 + n_indel % 3), "T", "unique_indel"))
            n_indel += 1

    edits.sort(key=lambda e: e[0])
    # sanity: no overlaps
    for a_, b_ in zip(edits, edits[1:]):
        assert a_[0] + len(a_[1]) <= b_[0], (a_, b_)

    # ---- apply edits, tracking R coordinates ---------------------------
    R, T = [], []
    truth = []
    last = 0
    r_off = 0
    for g, g_ref, new, target, cat in edits:
        assert G[g:g + len(g_ref)] == g_ref
        R.append(G[last:g])
        T.append(G[last:g])
        r_pos = sum(len(x) for x in R)  # 0-based start in R
        if target == "T":
            R.append(g_ref)
            T.append(new)
            truth.append((r_pos + 1, g_ref, new, cat))
        else:
            R.append(new)
            T.append(g_ref)
            truth.append((r_pos + 1, new, g_ref, cat))
        last = g + len(g_ref)
    R.append(G[last:])
    T.append(G[last:])
    R = "".join(R)
    T = "".join(T)

    # repeat coordinates in R (approximate: shift by indels before)
    def g_to_r(g):
        shift = 0
        for eg, eref, enew, tgt, _ in edits:
            if eg >= g:
                break
            if tgt == "R":
                shift += len(enew) - len(eref)
        return g + shift

    return R, T, truth, [(n, c, o, g_to_r(s), g_to_r(e)) for n, c, o, s, e in rep_coords]


def write_fasta(path, name, seq):
    with open(path, "w") as fh:
        fh.write(">%s\n" % name)
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


def simulate_reads(rng, genome, cov, read_len, insert_mean, insert_sd, err, out1, out2):
    n_pairs = int(len(genome) * cov / (2 * read_len))
    q = "I" * read_len
    L = len(genome)
    with open(out1, "w") as f1, open(out2, "w") as f2:
        for i in range(n_pairs):
            ins = max(read_len, int(rng.gauss(insert_mean, insert_sd)))
            s = rng.randrange(0, L - ins)
            frag = genome[s:s + ins]
            if rng.random() < 0.5:
                frag = revcomp(frag)
            r1 = frag[:read_len]
            r2 = revcomp(frag)[:read_len]
            if err > 0:
                r1 = "".join(mutate_base(rng, c) if rng.random() < err else c for c in r1)
                r2 = "".join(mutate_base(rng, c) if rng.random() < err else c for c in r2)
            f1.write("@p%d/1\n%s\n+\n%s\n" % (i, r1, q))
            f2.write("@p%d/2\n%s\n+\n%s\n" % (i, r2, q))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--length", type=int, default=200000)
    ap.add_argument("--cov", type=float, default=40)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--insert", type=int, default=400)
    ap.add_argument("--insert-sd", type=int, default=40)
    ap.add_argument("--err", type=float, default=0.002)
    ap.add_argument("--seed", type=int, default=20261129)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    R, T, truth, reps = build(args)
    write_fasta(os.path.join(args.outdir, "ref.fa"), "chr", R)
    write_fasta(os.path.join(args.outdir, "truth.fa"), "chr", T)
    with open(os.path.join(args.outdir, "truth.tsv"), "w") as fh:
        fh.write("#CHROM\tPOS\tREF\tALT\tCATEGORY\n")
        for pos, ref, alt, cat in truth:
            fh.write("chr\t%d\t%s\t%s\t%s\n" % (pos, ref, alt, cat))
    with open(os.path.join(args.outdir, "repeats.tsv"), "w") as fh:
        fh.write("#FAMILY\tCOPY\tSTRAND\tSTART0\tEND0\n")
        for r in reps:
            fh.write("%s\t%d\t%s\t%d\t%d\n" % r)
    rng = random.Random(args.seed + 1)
    simulate_reads(rng, T, args.cov, args.read_len, args.insert, args.insert_sd, args.err,
                   os.path.join(args.outdir, "reads_1.fq"), os.path.join(args.outdir, "reads_2.fq"))
    print("reference %d bp, truth %d bp, %d truth differences" % (len(R), len(T), len(truth)))


if __name__ == "__main__":
    main()
