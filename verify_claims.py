"""Check every number quoted in the deck, the speaker script and the report
against published/tables. Run: python3 -I verify_claims.py

Any claim that cannot be re-derived from the tables is a bug in the write-up.
This has already caught four of them, so it runs before every rebuild.
"""
import csv, math, sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "scripts"))
import sensitivity  # noqa: E402

T = Path(__file__).parent / "published" / "tables"
FLOOR_CLAIM = 0.0123
G_CEILING_CLAIM = 0.3373
checks, bad = 0, []


def eq(label, got, want, tol=5e-4):
    global checks
    checks += 1
    ok = abs(got - want) <= tol if isinstance(want, float) else got == want
    if not ok:
        bad.append(f"{label}: got {got!r}, write-up says {want!r}")


def read(name):
    return list(csv.DictReader(open(T / name), delimiter="\t"))


def f(r, k):
    try:
        return float(r[k])
    except (ValueError, TypeError, KeyError):
        return 0.0


R = read("gap_scores.tsv")
study = [r for r in R if r["tier"] in "ABC" and int(r["ribosome_intact"])]
ctrl = [r for r in R if r["tier"] == "D"]
frag = [r for r in R if r["tier"] == "E"]
arch = [r for r in R if r["tier"] == "F"]
tierg = [r for r in R if r["tier"] == "G"]
gap = lambda r: f(r, "L1_hard_whole_all")  # noqa: E731
mean = lambda v: sum(v) / len(v)  # noqa: E731

# --- cohort composition (report p1, p7; slide 1)
eq("genomes scored", len(R), 386)
eq("study set", len(study), 321)
eq("free-living controls", len(ctrl), 13)
eq("fragmented controls", len(frag), 8)
eq("incompleteness controls", len(tierg), 30)
eq("archaea out of scope", len(arch), 1)
eq("excluded plasmid records", sum(1 for r in R if not int(r["ribosome_intact"])), 13)
eq("tier A study", sum(1 for r in study if r["tier"] == "A"), 23)
eq("tier B study", sum(1 for r in study if r["tier"] == "B"), 148)
eq("tier C study", sum(1 for r in study if r["tier"] == "C"), 150)
eq("predicted CDS", sum(int(r["n_cds"]) for r in R), 578334)

C = read("codon_counts.tsv")
eq("codons counted (millions)", sum(int(r["whole_total"]) for r in C) / 1e6, 179.9, 0.05)

# --- the three controls (report p1, p2; slide 2)
eq("every free-living control is exactly zero", max(gap(r) for r in ctrl), 0.0, 1e-9)
eq("control L2 worst", max(f(r, "L2") for r in ctrl), 0.05)
eq("control L3 mean", mean([f(r, "L3") for r in ctrl]), 0.058, 1e-3)
eq("control L4 mean", mean([f(r, "L4") for r in ctrl]), 0.171, 1e-3)
eq("artifact floor", max(gap(r) for r in frag), FLOOR_CLAIM, 5e-5)
eq("archaeon L4", f(arch[0], "L4"), 0.89, 5e-3)
eq("archaeon is Methanocaldococcus",
   arch[0]["organism"].startswith("Methanocaldococcus"), True)
eq("the real Lactococcus is now a control",
   any(r["organism"].startswith("Lactococcus") for r in ctrl), True)

# --- tier G, the incompleteness control (report p1 table, p4 table; slide 2)
buckets = defaultdict(list)
for r in tierg:
    parts = r["accession"].split("_")
    buckets[(parts[1], parts[2])].append(gap(r))
for src, lvl, m, mx in (("5845", "95pct", 2.4, 7.2), ("5845", "90pct", 1.5, 3.1),
                        ("5845", "85pct", 5.9, 9.7), ("5845", "80pct", 4.3, 4.7),
                        ("5845", "70pct", 22.0, 45.8),
                        ("1975", "95pct", 6.2, 11.7), ("1975", "90pct", 13.9, 16.6),
                        ("1975", "85pct", 25.2, 33.7), ("1975", "80pct", 21.2, 29.8),
                        ("1975", "70pct", 23.1, 27.4)):
    v = buckets[(src, lvl)]
    eq(f"tierG {src} {lvl} n", len(v), 3)
    eq(f"tierG {src} {lvl} mean %", 100 * mean(v), m, 0.05)
    eq(f"tierG {src} {lvl} max %", 100 * max(v), mx, 0.05)
eq("tier G overall mean %", 100 * mean([gap(r) for r in tierg]), 12.58, 0.01)
small = [v for (src, _), vals in buckets.items() if src == "1975" for v in vals]
eq("incompleteness ceiling", max(small), G_CEILING_CLAIM, 5e-5)

# --- H2 (the 86% claim)
at_floor = [r for r in study if gap(r) <= FLOOR_CLAIM]
eq("at or below floor", len(at_floor), 277)
eq("share at floor (%)", 100 * len(at_floor) / len(study), 86.0, 0.4)
eq("study median gap", sorted(gap(r) for r in study)[len(study) // 2], 0.0)
eq("tier A at floor", sum(1 for r in at_floor if r["tier"] == "A"), 10)

for tier, med, avg in (("A", 1.89, 11.14), ("B", 0.02, 1.53), ("C", 0.00, 0.49)):
    v = sorted(gap(r) for r in study if r["tier"] == tier)
    eq(f"tier {tier} median %", 100 * v[len(v) // 2], med, 0.01)
    eq(f"tier {tier} mean %", 100 * mean(v), avg, 0.01)
eq("tier D mean %", 100 * mean([gap(r) for r in ctrl]), 0.00, 0.005)
eq("tier E mean %", 100 * mean([gap(r) for r in frag]), 0.15, 0.01)

# --- H1 regression (report p1, p3; slide 3)
xs = [math.log10(float(r["n_cds"])) for r in study]
ys = [gap(r) for r in study]
mx, my = mean(xs), mean(ys)
slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
eq("slope", slope, -0.063, 5e-4)
resid = [y - (slope * x + (my - slope * mx)) for x, y in zip(xs, ys)]
eq("residual sd", (sum(e * e for e in resid) / len(resid)) ** 0.5, 0.063, 5e-4)

genus = {}
for r in study:
    org = r["organism"] or r["species"]
    key = org.split()[1] if org.startswith("Candidatus") else org.split()[0]
    genus.setdefault(key, []).append(r)
reps = [max(v, key=lambda r: int(r["n_cds"])) for v in genus.values()]
gx = [math.log10(float(r["n_cds"])) for r in reps]
gy = [gap(r) for r in reps]
gmx, gmy = mean(gx), mean(gy)
gslope = sum((x - gmx) * (y - gmy) for x, y in zip(gx, gy)) / sum((x - gmx) ** 2 for x in gx)
eq("genus-level slope", gslope, -0.060, 1e-3)
eq("genera", len(reps), 203)

# --- H4 layer means (report p3 table)
for tier, rows_, want in (("A", [r for r in study if r["tier"] == "A"], (0.111, 0.315, 0.687, 0.647)),
                          ("B", [r for r in study if r["tier"] == "B"], (0.015, 0.049, 0.391, 0.265)),
                          ("C", [r for r in study if r["tier"] == "C"], (0.005, 0.019, 0.104, 0.202)),
                          ("D", ctrl, (0.000, 0.019, 0.058, 0.171))):
    for key, w in zip(("L1_hard_whole_all", "L2", "L3", "L4"), want):
        eq(f"tier {tier} mean {key}", mean([f(r, key) for r in rows_]), w, 1e-3)
# The write-up claims modification and maturation both exceed charging, which
# exceeds decoding, at every tier -- but NOT that L3 > L4 everywhere, which is
# false in tiers C and D. An earlier draft said it was, and this caught it.
eq("L3 and L4 both over L2, and L2 over L1, at every tier",
   all(min(mean([f(r, "L3") for r in g_]), mean([f(r, "L4") for r in g_]))
       > mean([f(r, "L2") for r in g_]) > mean([gap(r) for r in g_])
       for g_ in ([r for r in study if r["tier"] == t] for t in "ABC")), True)
eq("L3 over L4 only in the two most reduced tiers",
   [mean([f(r, "L3") for r in g_]) > mean([f(r, "L4") for r in g_])
    for g_ in ([r for r in study if r["tier"] == t] for t in "ABC")] + [
       mean([f(r, "L3") for r in ctrl]) > mean([f(r, "L4") for r in ctrl])],
   [True, True, False, False])

# --- the ten, and which survive incompleteness (report p4 table; slide 3)
O = [r for r in read("outliers.tsv") if r["outlier"] == "1"]
eq("outliers", len(O), 10)
eq("exceed incompleteness",
   sum(1 for r in O if r["evidence"] == "exceeds_incompleteness"), 2)
eq("supported on a closed assembly",
   sum(1 for r in O if r["evidence"] == "supported"), 6)
eq("the assembly cannot explain it",
   sum(1 for r in O
       if r["evidence"] in ("supported", "exceeds_incompleteness")), 8)
eq("still assembly-limited",
   sum(1 for r in O if r["evidence"] == "assembly_limited"), 2)
TABLE = [("Tremblaya princeps PCVAL", 139, 58.0, 8.1, "exceeds_incompleteness"),
         ("Tremblayella princeps", 144, 50.0, 6.9, "exceeds_incompleteness"),
         ("Hodgkinia cicadicola", 150, 37.5, 4.9, "supported"),
         ("Phytoplasma cynodontis", 499, 37.1, 5.2, "supported"),
         ("Methylopumilus sp.", 755, 34.4, 5.0, "supported"),
         ("Tremblayella endosymbiont", 144, 33.6, 4.3, "supported"),
         ("Phytoplasma australasiaticum", 640, 33.4, 4.7, "assembly_limited"),
         ("Acidiferrales bacterium", 2047, 28.6, 4.5, "supported"),
         ("Terriglobales bacterium", 2361, 21.2, 3.4, "supported"),
         ("Phytoplasma sacchari", 542, 20.0, 2.5, "assembly_limited")]
for name, kb, g, z, ev in TABLE:
    hit = [r for r in O if name in r["organism"]]
    eq(f"outlier present: {name}", len(hit), 1)
    if hit:
        r = hit[0]
        eq(f"{name} gap %", 100 * gap(r), g, 0.05)
        eq(f"{name} z", float(r["residual_z"]), z, 0.05)
        eq(f"{name} kb", round(int(r["genome_bp"]) / 1000), kb)
        eq(f"{name} evidence", r["evidence"], ev)
eq("every outlier clears the floor", all(gap(r) > FLOOR_CLAIM for r in O), True)
eq("every outlier ribosome-intact", all(int(r["ribosome_intact"]) for r in O), True)
eq("six of the ten clear the assembly gate",
   sum(int(r["assembly_quality_ok"]) for r in O), 6)
# The gate was loosened on 23 Dec, in the direction the hypothesis wants, so the
# write-up quotes what it is worth and that number is checked like any other.
eq("none of the ten cleared the pre-23-Dec gate",
   sum(int(r["assembly_quality_strict"]) for r in O), 0)
eq("exceeds == flagged and over the ceiling",
   all(((gap(r) > G_CEILING_CLAIM) and not int(r["assembly_quality_ok"]))
       == (r["evidence"] == "exceeds_incompleteness") for r in O), True)
# --- the assembly gate itself (report p5)
# The 528 / 514 pair the write-up quotes is the whole 3,286-genome download
# pool, which is on the cluster and not in these tables; scripts/scan-style
# counts produced it. What IS checkable here is the same fact in the scored
# cohort, and the claim that every one of them is a complete assembly.
mags = [r for r in R if int(r["is_mag"])]
eq("metagenome-derived genomes in the cohort", len(mags), 62)
eq("of those, closed single contigs", sum(1 for r in mags if int(r["closed"])), 57)
eq("all of them at Complete Genome level",
   all(r["assembly_level"] == "Complete Genome" for r in mags), True)
tiny = [r for r in study if int(r["genome_bp"]) < 300_000
        and r["checkm_completeness"] not in ("", None)]
eq("every genome under 300 kb is closed", all(int(r["closed"]) for r in tiny), True)
eq("every genome under 300 kb fails CheckM",
   all(float(r["checkm_completeness"]) < 95 for r in tiny), True)
eq("genomes under 300 kb with a CheckM score", len(tiny), 13)
eq("median CheckM under 300 kb",
   sorted(float(r["checkm_completeness"]) for r in tiny)[len(tiny) // 2], 30.8, 0.05)
eq("CheckM on the tier G source genome",
   float(next(r["checkm_completeness"] for r in R
              if r["accession"] == "GCF_000331975.1")), 44.6, 0.05)
eq("study genomes that are closed single contigs",
   sum(1 for r in study if int(r["closed"])), 266)

# --- mechanism (report p3)
above = [r for r in study if gap(r) > FLOOR_CLAIM]
eq("genomes above floor", len(above), 44)
eq("above floor with an unflagged assembly",
   sum(int(r["assembly_quality_ok"]) for r in above), 34)
eq("above floor unflagged under the pre-23-Dec gate",
   sum(int(r["assembly_quality_strict"]) for r in above), 6)
eq("above floor lacking tadA",
   sum("tadA" in r["L3_decode_gating_missing"] for r in above), 26)
eq("above floor lacking tilS",
   sum("tilS" in r["L3_decode_gating_missing"] for r in above), 11)
eq("at floor yet lacking tadA",
   sum("tadA" in r["L3_decode_gating_missing"] for r in study if gap(r) <= FLOOR_CLAIM), 50)
codon = Counter()
for r in above:
    for cd in filter(None, r["undecodable_codons"].split(";")):
        codon[cd] += 1
for cd, want in (("CGT", 23), ("CGA", 22), ("CGC", 20), ("CGG", 17), ("ATA", 21)):
    eq(f"{cd.replace('T', 'U')} unreadable in n genomes", codon[cd], want)
eq("tRNA-detection-sensitive genomes", sum(int(r["trna_sensitive"]) for r in R), 11)

# --- the tryptophan fix (report p6)
t4 = [r for r in study if r["transl_table"] == "4"]
eq("table-4 study genomes", len(t4), 88)
eq("table-4 genomes before the ribosome gate",
   sum(1 for r in R if r["transl_table"] == "4" and r["tier"] in "ABC"), 94)
eq("table-4 genomes still unable to read UGA",
   sum(1 for r in t4 if "TGA" in r["undecodable_codons"].split(";")), 10)
eq("Hodgkinia after the fix",
   100 * gap([r for r in R if r["accession"] == "GCA_000699475.1"][0]), 37.51, 0.01)
eq("Nasuia after the fix",
   100 * gap([r for r in R if r["accession"] == "GCA_000442605.1"][0]), 16.97, 0.01)

# --- rescue (report p2)
calls = read("gene_calls_resolved.tsv")
eq("calls restored by rescue",
   sum(1 for c in calls if c["call"] == "confident" and c["call_raw"] != "confident"), 4346)

# --- the host search (report p5; slide 3)
H = read("host_candidates.tsv")
TREM = "GCA_000220965.1"
AARS = {"alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gltX", "glyQ", "glyS",
        "glyQS", "hisS", "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS",
        "serS", "thrS", "trpS", "tyrS", "valS"}
present = {c["gene"] for c in calls
           if c["accession"] == TREM and c["call"] == "confident"}
trem = [r for r in O if r["accession"] == TREM][0]
missing = sorted(set((trem["L3_missing"] + ";" + trem["L4_missing"]).split(";")) - {""}
                 | (AARS - present))
eq("Tremblaya missing genes", len(missing), 53)
mor = {r["missing_gene"] for r in H if r["symbiont"] == TREM
       and r["donor_type"] == "cosymbiont" and r["status"] == "candidate"}
euk = {r["missing_gene"] for r in H if r["symbiont"] == TREM
       and r["donor_type"] == "eukaryote_host" and r["status"] == "candidate"}
eq("Moranella supplies", len(mor), 33)
eq("Moranella supplies tadA", "tadA" in mor, True)
eq("Moranella alone supplies", len(mor - euk), 10)
eq("mealybug supplies", len(euk), 25)
eq("neither donor supplies", len(set(missing) - mor - euk), 18)
eq("no bacteria-specific gene found in the insect",
   sum(1 for r in H if r["interpretation"].endswith("HGT_candidate")), 0)
host_hits = [r for r in H if r["donor_type"] == "eukaryote_host"]
eq("host hits", len(host_hits), 104)
eq("host hits in spliced genes",
   sum(1 for r in host_hits if int(r["cds_exons"]) >= 2), 89)
eq("host hits rejected outright",
   sum(1 for r in host_hits if r["interpretation"].startswith("likely_symbiont")), 0)
hod = {r["missing_gene"] for r in H if r["symbiont"] == "GCA_000699475.1"
       and r["status"] == "candidate"}
eq("Karelsulcia supplies Hodgkinia", len(hod), 8)
eq("Karelsulcia supplies tilS", "tilS" in hod, True)

# --- model library (report p7)
M = read("models.tsv")
eq("ArfA replaced by the Pfam model",
   any(m["model"].startswith("PF03889") for m in M), True)
eq("NF015826.7 is gone", any(m["model"] == "NF015826.7" for m in M), False)

# --- theses (theses.docx, one page) ------------------------------------------
# The theses footer claims every number in it is re-derived here, so the ones it
# prints in its own words are asserted again rather than assumed covered above.
eq("theses: Nasuia kb",
   round(min(int(r["genome_bp"]) for r in study) / 1000), 112)
eq("theses: genomes scored", len(R), 386)
eq("theses: genes scored", sum(int(r["n_cds"]) for r in R), 578334)
eq("theses: free-living controls all exactly zero",
   (len(ctrl), max(gap(r) for r in ctrl)), (13, 0.0))
eq("theses: artifact floor %", 100 * max(gap(r) for r in frag), 1.23, 5e-3)
eq("theses: at or below the floor %",
   100 * sum(gap(r) <= max(gap(x) for x in frag) for r in study) / len(study),
   86.0, 0.5)
eq("theses: median gap", sorted(gap(r) for r in study)[len(study) // 2], 0.0)
uz = [r for r in tierg if r["accession"].split("_")[1] == "1975"]
eq("theses: 263 kb source size",
   round(next(int(r["genome_bp"]) for r in R
              if r["accession"] == "GCF_000331975.1") / 1000), 263)
eq("theses: 85% recovery mean %", 100 * mean(buckets[("1975", "85pct")]), 25.0, 0.5)
eq("theses: incompleteness worst case %",
   100 * max(gap(r) for r in uz), 33.7, 0.05)
eq("theses: 8 of 10 on an assembly that cannot explain it",
   sum(1 for r in O
       if r["evidence"] in ("supported", "exceeds_incompleteness")), 8)
eq("theses: largest gap %", 100 * max(gap(r) for r in study), 58.0, 0.05)
eq("theses: accessory layers over charging over decoding, every tier",
   all(min(mean([f(r, "L3") for r in g_]), mean([f(r, "L4") for r in g_]))
       > mean([f(r, "L2") for r in g_]) > mean([gap(r) for r in g_])
       for g_ in ([r for r in study if r["tier"] == t] for t in "ABC")), True)

# --- step 11, the read check (report p5) ------------------------------------
RV = {r["accession"]: r for r in read("read_validation.tsv")}
h = RV.get("GCA_000699475.1")
eq("read check: Hodgkinia present", h is not None, True)
if h:
    eq("read check: mean depth", float(h["mean_depth"]), 315.1, 0.05)
    eq("read check: nothing uncovered", float(h["frac_uncovered"]), 0.0)
    eq("read check: no collapsed-repeat windows", int(h["n_spike_windows"]), 0)
    eq("read check: tRNAs called on reads", int(h["n_trna_reads"]), 668)
    eq("read check: support baseline", int(h["support_baseline_reads"]), 35)
    eq("read check: support required", int(h["min_support_required"]), 7)
    eq("read check: candidates surviving every filter", int(h["n_trna_novel"]), 0)
    eq("read check: median recruited identity",
       float(h["median_read_identity"]), 1.0)
    eq("read check: verdict", h["verdict"], "not_refuted")

# --- methods: cohort, detection and the re-check rule (slide 2, report p2-4) -
tiers = Counter(r["tier"] for r in read("genome_tiers.tsv"))
eq("methods: genomes per tier", [tiers[t] for t in "ABCDEFG"], [34, 150, 150, 13, 8, 1, 30])
eq("methods: study genomes per tier",
   [sum(r["tier"] == t for r in study) for t in "ABC"], [23, 148, 150])
eq("methods: study genomes on table 4", sum(r["transl_table"] == "4" for r in study), 88)
calls = [r for r in read("gene_calls_resolved.tsv") if r["layer"] != "CORE"]
how = {(r["accession"], r["gene"]): r["evidence"] for r in read("rescue.tsv")}
back = [r for r in calls if r["call"] == "confident" and r["call_raw"] not in ("", "confident")]
eq("methods: gene calls", len(calls), 24704)
eq("methods: genes searched", len({r["gene"] for r in calls}), 64)
eq("methods: passed the cutoff", sum(r["call_raw"] in ("", "confident") for r in calls), 14702)
eq("methods: restored", len(back), 4346)
eq("methods: restored by length",
   sum(how[(r["accession"], r["gene"])] == "hmm_orf_length" for r in back), 4295)
eq("methods: restored by tblastn",
   sum(how[(r["accession"], r["gene"])] == "tblastn" for r in back), 51)
detectors = Counter(r["detector"] for r in read("trna_calls.tsv"))
eq("methods: tRNAscan-SE and ARAGORN-only calls",
   [detectors["trnascan"], detectors["aragorn"]], [16108, 164])
eq("methods: tRNA-sensitive genomes", sum(int(r["trna_sensitive"]) for r in R), 11)
sens = sensitivity.run(T)
for key, want in (("reproduced", 321), ("at_floor", 277), ("at_floor_strict", 272),
                  ("changed", 27), ("max_increase_points", 1.7), ("weak_tadA", 46),
                  ("weak_tilS", 17), ("slope_strict", -0.0641), ("outliers", 10),
                  ("same_outliers", True)):
    eq(f"sensitivity: {key}", sens[key], want)

print(f"{checks} claims checked, {len(bad)} wrong")
for b in bad:
    print("  FAIL", b)
sys.exit(1 if bad else 0)
