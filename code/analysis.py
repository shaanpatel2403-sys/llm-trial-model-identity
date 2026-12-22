"""Reproduces every number in the paper that derives from the supplementary data file.

Model identity and harms reporting in randomized trials of large language models in health care: a cross-sectional
meta-research study of 90 trials. Patel S, Nischal SA, Patel NK.

Usage:  python analysis.py ../data/trial_data.xlsx
Needs:  Python 3.10 or later, numpy 1.22 or later, scipy 1.7 or later (binomtest), statsmodels 0.13 or later, openpyxl 3.0 or later.
        The paper's numbers were produced with Python 3.13, NumPy 2.5.3, SciPy 1.18.1, statsmodels 0.15.0, and openpyxl 3.1.5;
        the figures were drawn separately with Matplotlib 3.11.2.

Not derived from the data file: the search and screening counts (Figure 1); the comparator values of Martindale and colleagues
(entered below from Table 3 of that report) and of Chen and colleagues (BMJ 2026;395:e100855, quoted in the Discussion); the agreement statistic; the one trial's CONSORT 2010 adherence before its supplement
was obtained (38.2%, the reviewers' first scoring; the data file holds the final scores, which give 91.4%); and the vendor dates
quoted in the Discussion (Model_availability sheet, with sources).

Conventions, as in the Methods: per-trial adherence is the proportion of applicable items fully reported (lenient: partially
reported items count half); item-level adherence is the mean item score (1, 0.5, 0; NA excluded); quartiles use linear
interpolation; proportions carry Wilson 95% confidence intervals; percentages are rounded half up; the 95% CI for the median
within-trial difference is the distribution-free interval from order statistics that inverts the sign test.
The composite primary outcome is coded in the data file as Model_respecifiable (version identifier and access date both reported)."""
import sys, re, math, datetime, collections
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
import openpyxl
from scipy import stats
import statsmodels.api as sm

if len(sys.argv) > 1: FN = sys.argv[1]
else:
    import glob
    _c = sorted(glob.glob("trial_data*.xlsx"))
    FN = _c[0] if _c else sys.exit("Usage: python analysis.py <path to the data file>")
wb = openpyxl.load_workbook(FN, read_only=True, data_only=True)


# ------------------------------------------------------------------------------------------------ helpers
def half_up(x, nd=1):
    q = Decimal(1) if nd == 0 else Decimal("1." + "0" * nd)
    return str(Decimal(repr(round(float(x), 9))).quantize(q, rounding=ROUND_HALF_UP))


def pct(k, n):   # percentage to one decimal place, half up, as in the paper
    return str((Decimal(k) * 100 / Decimal(n)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def wilson(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h) * 100, min(1.0, c + h) * 100


def prop(k, n):
    lo, hi = wilson(k, n)
    return f"{k}/{n} ({pct(k, n)}%, 95% CI {half_up(lo)}–{half_up(hi)})"


def pval(p):
    return "P<0.001" if p < 0.001 else (f"P={p:.2f}" if p >= 0.1 else f"P={p:.3f}")


def quart(x):
    return [float(np.percentile(x, p)) for p in (50, 25, 75)]


def mqi(x):
    m, a, b = quart(x)
    return f"{half_up(m)}% (IQR {half_up(a)}–{half_up(b)})"


def show(label, value):
    print(f"  {label:68} {value}")


def section(title):
    print("\n" + title.upper())


# ------------------------------------------------------------------------------------------------ data
ch = list(wb["Characteristics"].iter_rows(values_only=True))
C = {r[0]: dict(zip(ch[2], r)) for r in ch[3:] if r[0]}
inc = [r[0] for r in list(wb["Summary"].iter_rows(values_only=True))[4:] if r[0]]          # in the order of the data file
assert set(inc) == {s for s in C if C[s]["Eligibility_decision"] == "Include"}              # the analyzed trials: Eligibility_decision Include
N = len(inc)
ar = list(wb["Analysis_ready"].iter_rows(values_only=True))
A = {r[0]: dict(zip(ar[3], r)) for r in ar[4:] if r[0]}
ROB = {r[0]: r[4] for r in list(wb["RoB2"].iter_rows(values_only=True))[4:] if r[0] and r[2] == "D1"}


def matrix(sheet):
    """item rows of a score matrix: {item: {trial: score or None for NA}}, in checklist order, with the item text"""
    rows = list(wb[sheet].iter_rows(values_only=True)); hdr = rows[3]; col = {h: i for i, h in enumerate(hdr)}
    tcol = hdr.index(next(h for h in hdr if str(h).startswith("Checklist item")))
    out, text = {}, {}
    for r in rows[4:]:
        if str(r[0]).startswith("Items applicable"): break          # summary rows follow the items
        if r[0] is None or r[1] is None or r[col[inc[0]]] is None: continue   # section headings
        it = str(r[0]).strip(); text[it] = r[tcol]
        out[it] = {s: (None if str(r[col[s]]).strip().upper() in ("NA", "N/A") else float(r[col[s]])) for s in inc}
    return out, text


M = {}; TXT = {}
for key, sheet in (("CONSORT 2010", "CONSORT2010"), ("CONSORT-AI", "CONSORT_AI"), ("TRIPOD-LLM", "TRIPOD_LLM")):
    M[key], TXT[key] = matrix(sheet)
assert (len(M["CONSORT 2010"]), len(M["CONSORT-AI"]), len(M["TRIPOD-LLM"])) == (37, 14, 60)


def adherence(inst, s, lenient=False, override=None):
    v = []
    for it, d in M[inst].items():
        x = d[s] if override is None or it not in override else override[it](s, d[s])
        if x is not None: v.append(x)
    full = sum(1 for x in v if x == 1); part = sum(1 for x in v if x == 0.5)
    return (full + (0.5 * part if lenient else 0)) / len(v) * 100


CA = np.array([adherence("CONSORT-AI", s) for s in inc]); C10 = np.array([adherence("CONSORT 2010", s) for s in inc])
TL = np.array([adherence("TRIPOD-LLM", s) for s in inc])
live = [s for s in inc if A[s]["Live_clinical_workflow"] == "Yes"]; NL = len(live)
V = lambda s: A[s]["LLM_version_reported_norm"] == "Yes"
AC = lambda s: A[s]["LLM_access_date_reported"] == "Yes"
OPEN = {str(r[0]).strip() for r in wb["Model_availability"].iter_rows(values_only=True) if r[1] == "Open weights"}   # open-weights families
assert OPEN == {"Llama", "Mistral", "DeepSeek", "Command R+", "EVA2.0", "Falcon", "Qwen", "DialoGPT", "GPT-2"}, OPEN
only_open = lambda s: all(m.strip() in OPEN for m in str(A[s]["Models_evaluated"]).split(";"))
harm_no = lambda s: A[s]["Harms_prespecified"] not in ("Yes", "Partial")

# ------------------------------------------------------------------------------------------------ results
section("Study characteristics")
nr = [float(A[s]["N_randomised_norm"]) for s in inc if str(A[s]["N_randomised_norm"]) != "Not reported"]
m, a, b = np.percentile(nr, [50, 25, 75])
show("Trials analyzed", N)
show("Participants randomized, median (IQR); trials reporting", f"{half_up(m, 0)} ({half_up(a, 0)}–{half_up(b, 0)}); {len(nr)}")
for lab, var, val in (("Multicenter", "Multicentre", "Yes"), ("Real patients involved", "Real_patients_involved", "Yes"),
                      ("Deployed in live clinical care", "Live_clinical_workflow", "Yes"), ("Industry-affiliated author", "Industry_author", "Yes"),
                      ("Published after TRIPOD-LLM", "Post_TRIPOD_LLM_bydate", "Yes")):
    k = sum(A[s][var] == val for s in inc); show(lab, f"{k} ({pct(k, N)}%)")
rob = collections.Counter(ROB[s] for s in inc)
show("Risk of bias, randomization domain: low / some concerns / high", f"{rob['Low']} / {rob['Some concerns']} / {rob['High']}")
RBT = {r[0]: str(r[5]) for r in list(wb["RoB2"].iter_rows(values_only=True))[4:] if r[0] and r[2] == "D1"}
nonrand = [s for s in inc if ROB[s] == "High" and re.search(r"alternat|chose which arm|identification numbers|replacements", RBT[s])]
show("High risk because allocation was not, or not wholly, random", f"{len(nonrand)}" + (f" ({', '.join(nonrand)})" if nonrand else ""))


def lead_country(c):
    """country of the coordinating investigators, as recorded first; None where no country is stated or the trial ran online"""
    c = str(c).strip()
    if c.startswith("Hong Kong"): return "Hong Kong"
    if re.match(r"^(USA|United States)", c): return "USA"
    if c.startswith("China"): return "China"
    if c.lower().startswith(("not stated", "online")): return None
    if c.startswith(("Turkiye", "Turkey")): return "Turkey"
    if c.startswith(("UK", "United Kingdom")): return "UK"
    if c.startswith(("South Korea", "Czech")): return " ".join(c.split()[:2])
    return re.split(r"[ ,(\-]", c)[0]


section("Table 1")
P_ = lambda k: f"{k} ({pct(k, N)})"
yr = collections.Counter(str(C[s]["Year"])[:4] for s in inc)
_y0 = min(int(y) for y in yr)
show("Year of publication " + ("2023" if _y0 == 2023 else f"{_y0}–2023"), P_(sum(v for y, v in yr.items() if int(y) <= 2023)))
for y in ("2024", "2025", "2026"): show(f"Year of publication {y}", P_(yr[y]))
show("Published after CONSORT-AI (September 2020)", P_(sum(str(C[s]["Published_post_CONSORT_AI"]).startswith("Yes") for s in inc)))
show("Published after TRIPOD-LLM (January 2025)", P_(sum(A[s]["Post_TRIPOD_LLM_bydate"] == "Yes" for s in inc)))
dc = collections.Counter(A[s]["Design_class"] for s in inc)
for k in ("Parallel", "Crossover or within-subject", "Cluster", "Factorial"): show(f"Design: {k}", P_(dc[k]))
lc = {s: lead_country(C[s]["Country_of_conduct"]) for s in inc}; cn = collections.Counter(lc.values())
others = sorted(k for k in cn if k not in ("USA", "China", None))
show("Conducted in the United States / China", f"{P_(cn['USA'])} / {P_(cn['China'])}")
show(f"Conducted elsewhere ({len(others)} countries and regions; {cn[None]} without a country)", P_(N - cn["USA"] - cn["China"]))
show("Countries and regions in all", len(others) + 2)
ic = collections.Counter(A[s]["Income_setting_norm"] for s in inc)
for k, lab in (("HIC", "High"), ("UMIC", "Upper-middle"), ("LMIC", "Lower-middle"), ("Mixed", "Mixed")): show(f"{lab} income setting", P_(ic[k]))
rg = collections.Counter(A[s]["Prospectively_registered"] for s in inc)
show("Registered in a trial registry", P_(rg["Prospective"] + rg["Retrospective"] + rg["Timing not established"]))
show("Prospective / retrospective / timing not established", f"{P_(rg['Prospective'])} / {rg['Retrospective']} / {rg['Timing not established']}")
show("Preregistered outside a trial registry", rg["Preregistered (non-registry)"])
show("Protocol accessible", P_(sum(A[s]["Protocol_accessible"] == "Yes" for s in inc)))
nfz = sum(A[s]["Model_frozen_during_trial"] == "NA" for s in inc)
show("Model held constant: not applicable (outputs generated in advance)", nfz)
fz = sum(A[s]["Model_frozen_during_trial"] in ("Not reported", "Unclear") for s in inc)
show("Whether model held constant not addressed: of all trials; of the trials to which it applied", f"{P_(fz)}; {fz} of {N - nfz} ({pct(fz, N - nfz)}%)")

section("Model identity (primary outcome)")
lv, la, lb = sum(V(s) for s in live), sum(AC(s) for s in live), sum(V(s) and AC(s) for s in live)
show("Live clinical care", f"{NL} of {N} ({pct(NL, N)}%)")
show("Live care: version identifier", prop(lv, NL)); show("Live care: access date", prop(la, NL))
show("Live care: both (primary outcome)", prop(lb, NL))
trl = sum(V(s) and (AC(s) or only_open(s)) for s in live); tra = sum(V(s) and (AC(s) or only_open(s)) for s in inc)
show("Sensitivity: access date required only for closed-source models (live)", prop(trl, NL))
live_period = sum(V(s) and (AC(s) or M["CONSORT 2010"]["14a"][s] == 1) for s in live)   # 14a: dates of recruitment and follow-up
show("Sensitivity: version identifier alone (live)", prop(lv, NL))
show("Sensitivity: live-use period (CONSORT 2010 14a fully reported) as access (live)", prop(live_period, NL))
show("Sensitivity: TRIPOD-LLM rule, all trials", prop(tra, N))
av, aa, ab = sum(V(s) for s in inc), sum(AC(s) for s in inc), sum(V(s) and AC(s) for s in inc)
show("All trials: version identifier", prop(av, N)); show("All trials: access date", prop(aa, N)); show("All trials: both", prop(ab, N))
show("All trials: neither", prop(sum(not V(s) and not AC(s) for s in inc), N))
show("Did not address whether the model was held constant", f"{fz} ({pct(fz, N)}%)")
lvs = [s for s in live if V(s)]
show("Live care version identifiers: dated vendor snapshot / open-weights checkpoint", f"{sum(not only_open(s) for s in lvs)} / {sum(only_open(s) for s in lvs)}")

section("Harms and oversight (primary outcome)")
hl = collections.Counter(A[s]["Harms_prespecified"] for s in live); ha = collections.Counter(A[s]["Harms_prespecified"] for s in inc)
show("Live care: harms outcome prespecified", prop(hl["Yes"], NL))
show("Live care: harms outcome yes / partially", f"{hl['Yes']} / {hl['Partial']}")
show("Live care: no prespecified harms outcome (primary outcome)", prop(sum(harm_no(s) for s in live), NL))
show("All trials: yes / partially / no", f"{ha['Yes']} ({pct(ha['Yes'], N)}%) / {ha['Partial']} ({pct(ha['Partial'], N)}%) / "
     f"{sum(harm_no(s) for s in inc)} ({pct(sum(harm_no(s) for s in inc), N)}%)")
ov = [s for s in inc if A[s]["Human_oversight_described"] == "No"]
show("No human oversight described; of these no harms outcome; in live care", f"{len(ov)}; {sum(harm_no(s) for s in ov)}; "
     f"{sum(harm_no(s) and s in live for s in ov)}")

section("Reporting guideline use")
gi = {s: str(A[s]["Guideline_indicated"]) for s in inc}; gc = {s: A[s]["Indicated_guideline_cited"] for s in inc}
ds = sum(any(g in gi[s] for g in ("DECIDE-AI", "CONSORT-EHEALTH", "SQUIRE")) for s in inc)
show("Design-specific guideline indicated", f"{ds} ({pct(ds, N)}%)")
for g in ("CONSORT-EHEALTH", "DECIDE-AI", "SQUIRE"):
    k = sum(g in gi[s] for s in inc); kc = sum(gc[s] == g for s in inc); show(f"  {g} indicated / cited or filed", f"{k} / {kc}")
used = sum(gc[s] != "No" for s in inc); show("Indicated guideline cited or filed", f"{used} of {ds} ({pct(used, ds)}%)")
for lab, var in (("Cited CONSORT-AI", "Cites_CONSORT_AI"), ("Cited TRIPOD-LLM", "Cites_TRIPOD_LLM"), ("Cited CONSORT 2025", "Cites_CONSORT_2025"),
                 ("Supplied a completed checklist", "Completed_checklist_supplied")):
    k = sum(A[s][var] == "Yes" for s in inc); show(lab, f"{k} ({pct(k, N)}%)")

section("Model availability")
cat = collections.Counter(A[s]["Model_identification"] for s in inc); show("Model identification", dict(cat))
fam = collections.Counter(f for s in inc for f in str(A[s]["Model_families"]).split("; ") if f != "None")
show("Model families (trials)", dict(fam.most_common(6)))
anyw = sum(A[s]["Any_model_withdrawn"] == "Yes" for s in inc); allw = sum(A[s]["All_models_withdrawn"] == "Yes" for s in inc)
show("At least one model withdrawn", f"{anyw} ({pct(anyw, N)}%)"); show("Every model withdrawn", prop(allw, N))
show("Every model withdrawn, live care", f"{sum(A[s]['All_models_withdrawn'] == 'Yes' for s in live)} of {NL}")
ow = [s for s in inc if any(m.strip() in OPEN for m in str(A[s]["Models_evaluated"]).split(";"))]
show("Open-weights model evaluated; every model evaluated open weights", f"{len(ow)}; {sum(only_open(s) for s in ow)}")

section("Setting")
show("Income group", dict(collections.Counter(A[s]["Income_setting_norm"] for s in inc)))

section("Adherence")
show("CONSORT-AI, median (IQR)", mqi(CA)); show("TRIPOD-LLM, median (IQR)", mqi(TL)); show("CONSORT 2010, median (IQR)", mqi(C10))
D = CA - C10; dq = quart(D); ds_ = np.sort(D); k = 1
while stats.binom.cdf(k, N, 0.5) <= 0.025: k += 1                 # k-th and (N-k+1)-th ordered differences
cover = 1 - 2 * stats.binom.cdf(k - 1, N, 0.5)
hi_, lo_ = int((D > 1e-9).sum()), int((D < -1e-9).sum())
show("Median within-trial difference (IQR)", f"{half_up(dq[0])} ({half_up(dq[1])}–{half_up(dq[2])})")
ordn = lambda n: f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"
show(f"95% CI ({ordn(k)} and {ordn(N - k + 1)} ordered differences, coverage {half_up(cover * 100)}%)", f"{half_up(ds_[k - 1])}–{half_up(ds_[N - k])}")
show("Higher / lower / tied on CONSORT-AI; sign test", f"{hi_} / {lo_} / {N - hi_ - lo_}; {pval(stats.binomtest(hi_, hi_ + lo_, 0.5).pvalue)}")


def pubdate(s):
    v = str(C[s]["Date_published"]); m_ = re.match(r"(\d{4})-(\d{2})(?:-(\d{2}))?", v)
    if m_: return datetime.date(int(m_.group(1)), int(m_.group(2)), int(m_.group(3)) if m_.group(3) else 15).toordinal()
    return datetime.date(int(str(C[s]["Year"])[:4]), 7, 1).toordinal()


# time, guideline citation and industry authorship are analyzed with the adjusted model in the section "Exploratory analyses" below


# ------------------------------------------------------------------------------------------------ items
def item_stats(inst, it):
    v = list(M[inst][it].values()); f = sum(1 for x in v if x == 1); p_ = sum(1 for x in v if x == 0.5)
    na = sum(1 for x in v if x is None); n = N - na; mean = Decimal(2 * f + p_) * 100 / Decimal(2 * n)
    lo, hi = wilson((f + 0.5 * p_), n)
    return dict(n=n, full=f, part=p_, na=na, mean=mean, shown=mean.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP), lo=lo, hi=hi)


section("Item-level adherence (Table 2; Supplementary Appendices 8, 9, and 13, the last with the comparator figure)")
for inst in ("CONSORT 2010", "CONSORT-AI", "TRIPOD-LLM"):
    S = {it: item_stats(inst, it) for it in M[inst]}
    print(f"  {inst}: item | trials applied to | adherence % | 95% CI | rank (1 = lowest; items of equal displayed adherence share a rank) | requirement")
    for it, d in S.items():
        rank = 1 + sum(1 for j in S if S[j]["shown"] < d["shown"])
        print(f"    {it:9} {d['n']:3}  {str(d['mean'].quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)):>5}  "
              f"{half_up(d['lo'])}–{half_up(d['hi'])}  {rank}/{len(S)}  {str(TXT[inst][it])[:70]}")
show("Scored cells (items x trials, including not applicable)", sum(len(M[i]) for i in M) * N)
show("TRIPOD-LLM 15 (patient and public involvement): fully reported", item_stats("TRIPOD-LLM", "15")["full"])
for inst, k_ in (("CONSORT-AI", 3), ("TRIPOD-LLM", 6)):
    S = {it: item_stats(inst, it) for it in M[inst]}
    show(f"Lowest scoring {inst} items", "; ".join(f"{it} {S[it]['shown']}%" for it in sorted(S, key=lambda j: S[j]["mean"])[:k_]))
i5 = item_stats("CONSORT-AI", "5 (i)")
show("CONSORT-AI 5 (i): fully reported", prop(i5["full"], N))
show("CONSORT-AI 5 (i): at least partially reported", f"{i5['full'] + i5['part']} ({pct(i5['full'] + i5['part'], N)}%)")
f7 = [s for s in inc if M["TRIPOD-LLM"]["7c"][s] == 1]
show("TRIPOD-LLM 7c fully reported; with a date; open-weights only", f"{len(f7)}; {sum(AC(s) for s in f7)}; {sum(only_open(s) and not AC(s) for s in f7)}")
MART = {"1a,b (i)": 89, "1a,b (ii)": 100, "2a (i)": 98, "4a (i)": 98, "4a (ii)": 74, "4b": 98, "5 (i)": 20, "5 (ii)": 97, "5 (iii)": 63,
        "5 (iv)": 97, "5 (v)": 100, "5 (vi)": 100, "19": 77, "25": 42}     # Martindale and colleagues, Table 3 (CONSORT-AI checklist labels)
assert set(MART) == set(M["CONSORT-AI"])
print("  Comparison with Martindale and colleagues: item | fully | partially | not | NA | full or NA % | any or NA % | comparator % | direction")
low_a = low_b = low_c = 0
for it, mv in MART.items():
    d = item_stats("CONSORT-AI", it)
    ra = Decimal(d["full"] + d["na"]) * 100 / N; rb = Decimal(d["full"] + d["part"] + d["na"]) * 100 / N
    low_a += ra < mv; low_b += rb < mv; low_c += (rb if it == "1a,b (i)" else ra) < mv   # comparator: 1a,b (i) credited for any reporting
    dirn = "Lower" if (ra < mv and rb < mv) else "Higher" if (ra > mv and rb > mv) else "Not consistent"
    print(f"    {it:9} {d['full']:3} {d['part']:3} {d['n'] - d['full'] - d['part']:3} {d['na']:3}  "
          f"{str(ra.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)):>5}  {str(rb.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)):>5}  {mv:3}  {dirn}")
show("Items lower than the comparator: comparator's convention / full or NA / any or NA", f"{low_c} / {low_a} / {low_b}")
show("Item 5 (i) credited only for a version identifier: full or NA %", str((Decimal(av) * 100 / N).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)))
mart_def = [sum(1 for it, dd in M["CONSORT-AI"].items() if dd[s] is None or dd[s] == 1 or (it == "1a,b (i)" and dd[s] == 0.5)) / 14 * 100 for s in inc]
show("Comparator's definition applied per trial (NA concordant; 1a,b (i) any reporting): median (IQR)", mqi(np.array(mart_def)))
show("D05395 CONSORT 2010 adherence, scored with its supplement", f"{half_up(C10[inc.index('D05395')])}%")

section("Sensitivity analyses (Supplementary Appendix 11)")
LCA = np.array([adherence("CONSORT-AI", s, True) for s in inc]); LC10 = np.array([adherence("CONSORT 2010", s, True) for s in inc])
LTL = np.array([adherence("TRIPOD-LLM", s, True) for s in inc])
show("Lenient: CONSORT-AI / TRIPOD-LLM / CONSORT 2010", f"{mqi(LCA)} / {mqi(LTL)} / {mqi(LC10)}")
show("Lenient: median difference; higher on CONSORT-AI", f"{half_up(np.median(LCA - LC10))}; {int(((LCA - LC10) > 1e-9).sum())} of {N}")
strict5 = {"5 (i)": lambda s, x: None if x is None else (1.0 if V(s) else (0.5 if x > 0 else 0.0))}
S5 = np.array([adherence("CONSORT-AI", s, override=strict5) for s in inc])
show("Item 5 (i) met only by a version identifier: CONSORT-AI", mqi(S5))
show("  median difference; higher on CONSORT-AI", f"{half_up(np.median(S5 - C10))}; {int(((S5 - C10) > 1e-9).sum())} of {N}")
for lab, keep in (("Published after TRIPOD-LLM", [A[s]["Post_TRIPOD_LLM_bydate"] == "Yes" for s in inc]),):
    k_ = np.array(keep); d_ = D[k_]
    show(f"{lab}: n; CONSORT-AI; CONSORT 2010", f"{int(k_.sum())}; {half_up(np.median(CA[k_]))}; {half_up(np.median(C10[k_]))}")
    show("  median difference; higher on CONSORT-AI", f"{half_up(np.median(d_))}; {int((d_ > 1e-9).sum())} of {int(k_.sum())}")
pt = np.array([A[s]["Post_TRIPOD_LLM_bydate"] == "Yes" for s in inc])
sd = [np.median(LCA - LC10), np.median(S5 - C10), np.median(D[pt])]
sh = [pct(int(((LCA - LC10) > 1e-9).sum()), N), pct(int(((S5 - C10) > 1e-9).sum()), N), pct(int((D[pt] > 1e-9).sum()), int(pt.sum()))]
show("Across the three sensitivity analyses: median difference; trials higher on CONSORT-AI",
     f"{half_up(min(sd))}–{half_up(max(sd))} points; {min(sh, key=float)}–{max(sh, key=float)}%")

section("Comparison with Chen and colleagues, BMJ 2026;395:e100855 (Discussion)")
_after = sum(1 for s in inc if pubdate(s) > datetime.date(2025, 12, 6).toordinal())
show("Trials first published after that review's search (December 6, 2025)", f"{_after} of {N}")
_main = [it for it in M["TRIPOD-LLM"] if not it.startswith("2")]   # the 48 main-checklist items (abstract items 2a to 2l scored separately)
_ca_all = [sum(1 for it in M["CONSORT-AI"] if M["CONSORT-AI"][it][s] == 1) / len(M["CONSORT-AI"]) * 100 for s in inc]
_tl_all = [sum(1 for it in _main if M["TRIPOD-LLM"][it][s] == 1) / len(_main) * 100 for s in inc]
show("Mean per-trial adherence, every item counted: CONSORT-AI / main TRIPOD-LLM checklist (theirs 59% / 40%)",
     f"{half_up(np.mean(_ca_all))}% / {half_up(np.mean(_tl_all))}% ({len(_main)} items)")
_5any = sum(1 for s in inc if (M["CONSORT-AI"]["5 (i)"][s] or 0) >= 0.5)
_6a = sum(1 for s in inc if M["TRIPOD-LLM"]["6a"][s] == 1)
_h19 = sum(1 for s in inc if M["CONSORT 2010"]["19"][s] == 1)
show("CONSORT-AI 5 (i) at least partially reported (theirs, a named model credited in full: 77%)", f"{_5any} ({pct(_5any, N)}%)")
show("TRIPOD-LLM 6a fully reported (theirs 1%)", f"{_6a} ({pct(_6a, N)}%)")
show("Version identifier", f"{av} ({pct(av, N)}%)")
show("CONSORT 2010 item 19, harms, fully reported (theirs, CONSORT 2025 item 27: 26%)", f"{_h19} ({pct(_h19, N)}%)")


# ------------------------------------------------------------------------------------------------ exploratory analyses
section("Exploratory analyses (Results; Figure 4; Supplementary Appendix 16)")
import warnings
warnings.filterwarnings("ignore")
cit = np.array([A[s]["Cites_CONSORT_AI"] == "Yes" or A[s]["Cites_TRIPOD_LLM"] == "Yes" for s in inc])
ind = np.array([A[s]["Industry_author"] == "Yes" for s in inc])
lvc = np.array([s in live for s in inc])
chk = np.array([A[s]["Completed_checklist_supplied"] == "Yes" for s in inc])
vid = np.array([V(s) for s in inc]); acc = np.array([AC(s) for s in inc])
years = np.array([(pubdate(s) - datetime.date(2024, 1, 1).toordinal()) / 365.25 for s in inc])   # first publication; mid-month, mid-year imputation
X = sm.add_constant(np.column_stack([cit, ind, lvc, years]).astype(float))
labels = [f"AI-specific guideline cited ({int(cit.sum())} versus {N - int(cit.sum())})", f"Industry-affiliated author ({int(ind.sum())} versus {N - int(ind.sum())})",
          f"Deployed in live clinical care ({int(lvc.sum())} versus {N - int(lvc.sum())})", "Publication date (per year)"]
print("  Fractional logistic regression of per-trial adherence (binomial family, logit link, HC1 robust standard errors): odds ratio (95% CI), "
      "P (Holm-adjusted across the 12 estimates)")
from statsmodels.stats.multitest import multipletests
fits = []
for inst, y in (("CONSORT 2010", C10), ("CONSORT-AI", CA), ("TRIPOD-LLM", TL)):
    fit = sm.GLM(y / 100, X, family=sm.families.Binomial()).fit(cov_type="HC1"); ci = fit.conf_int()
    for k, lab in enumerate(labels, 1):
        fits.append((inst, lab, np.exp(fit.params[k]), np.exp(ci[k][0]), np.exp(ci[k][1]), fit.pvalues[k]))
holm = multipletests([f_[5] for f_ in fits], method="holm")[1]
p3_ = lambda p_: "<0.001" if p_ < 0.001 else half_up(p_, 3)
for (inst, lab, o_, lo_, hi_, p_), ph in zip(fits, holm):
    show(f"{inst}: {lab}", f"{half_up(o_, 2)} ({half_up(lo_, 2)}–{half_up(hi_, 2)}), {p3_(p_)} (Holm {p3_(ph)})")
lgv = sm.Logit(vid.astype(float), sm.add_constant(years)).fit(disp=0)
show("Version identifier against publication date (logistic regression): odds ratio per year (95% CI), P",
     f"{half_up(np.exp(lgv.params[1]), 2)} ({half_up(np.exp(lgv.conf_int()[1][0]), 2)}–{half_up(np.exp(lgv.conf_int()[1][1]), 2)}), "
     f"{half_up(lgv.pvalues[1], 2)}")
allitems = [(i, it) for i in M for it in M[i]]
overall = np.array([np.mean([M[i][it][s] == 1 for i, it in allitems if M[i][it][s] is not None]) for s in inc])
q1, q3 = np.percentile(overall, [25, 75]); top = overall >= q3; bot = overall <= q1
show("Overall adherence (all applicable items of the three instruments): lower and upper quartiles; trials in each group",
     f"{half_up(q1 * 100)}% and {half_up(q3 * 100)}%; {int(bot.sum())} and {int(top.sum())}")
print("  Group | trials | version identifier | access date | both | median adherence CONSORT-AI / TRIPOD-LLM / CONSORT 2010 (%)")
for lab, g in (("All trials", np.ones(N, bool)), ("Citing CONSORT-AI or TRIPOD-LLM", cit), ("Citing neither", ~cit),
               ("Completed reporting checklist filed", chk), ("No completed checklist", ~chk),
               ("Highest quartile of overall adherence", top), ("Lowest quartile of overall adherence", bot)):
    n_ = int(g.sum()); f_ = lambda k: f"{k} ({pct(k, n_)}%)"
    print(f"    {lab:40} {n_:3}  {f_(int(vid[g].sum())):10} {f_(int(acc[g].sum())):10} {f_(int((vid & acc)[g].sum())):10} "
          f"{half_up(np.median(CA[g]))} / {half_up(np.median(TL[g]))} / {half_up(np.median(C10[g]))}")
lg = sm.Logit(vid.astype(float), sm.add_constant(overall * 10)).fit(disp=0)
show("Version identifier per 10 points of overall adherence: odds ratio (95% CI)",
     f"{half_up(np.exp(lg.params[1]), 2)} ({half_up(np.exp(lg.conf_int()[1][0]), 2)}–{half_up(np.exp(lg.conf_int()[1][1]), 2)})")


def gmean(i, it, g):
    v = [M[i][it][s] for s, gg in zip(inc, g) if gg and M[i][it][s] is not None]
    return (np.mean(v) if v else None), len(v)


print("  Item-level adherence (mean item score, %) in the highest and lowest quartiles: item | all | highest (trials) | lowest (trials) | Figure 4 panel")
nA = nB = shown = 0
for i, it in allitems:
    t_, nt = gmean(i, it, top); b_, nb = gmean(i, it, bot); a_ = np.mean([x for x in M[i][it].values() if x is not None])
    panel = ""
    if nt >= 5 and nb >= 5:
        shown += 1
        if t_ - b_ >= 0.5 - 1e-9: panel = "A"; nA += 1
        elif t_ <= 0.5 + 1e-9: panel = "B"; nB += 1
    else: panel = "not shown"
    fmt = lambda v, n: "NA (0)" if n == 0 else f"{half_up(v * 100)} ({n})"
    print(f"    {i:12} {it:9} {half_up(a_ * 100):>5}  {fmt(t_, nt):>11}  {fmt(b_, nb):>11}  {panel}")
show("Items applicable to at least five trials in both quartiles; in panel A; in panel B", f"{shown}; {nA}; {nB}")
# each item contributes to overall adherence, so the quartiles are also redefined without the item in question
# (and, for the two requirements shared by CONSORT 2010 and TRIPOD-LLM, without both copies)
shared = {("CONSORT 2010", "24"): ("TRIPOD-LLM", "14c"), ("CONSORT 2010", "25"): ("TRIPOD-LLM", "14a")}
shared.update({v: k for k, v in list(shared.items())})


def panel_of(key, g_top, g_bot):
    (t_, nt), (b_, nb) = gmean(*key, g_top), gmean(*key, g_bot)
    if nt < 5 or nb < 5: return "not shown", None
    return ("A" if t_ - b_ >= 0.5 - 1e-9 else "B" if t_ <= 0.5 + 1e-9 else ""), t_ - b_


moved, maxchange = [], 0.0
for key in allitems:
    drop = {key, shared.get(key)}
    o = np.array([np.mean([M[i][it][s] == 1 for i, it in allitems if (i, it) not in drop and M[i][it][s] is not None]) for s in inc])
    lo_, hi_ = np.percentile(o, [25, 75])
    p0, g0 = panel_of(key, top, bot); p1, g1 = panel_of(key, o >= hi_, o <= lo_)
    if g0 is not None and g1 is not None: maxchange = max(maxchange, abs(g1 - g0))
    if p0 != p1: moved.append(f"{key[0]} {key[1]}: panel {p0 or 'none'} -> {p1 or 'none'} (difference {half_up(g1 * 100)} points)")
show("Quartiles redefined without the item: largest change in an item's difference (points)", half_up(maxchange * 100))
show("Items changing panel", "; ".join(moved) if moved else "none")
print("  Partial reporting (item scores pooled across trials): instrument | applicable | full | partial | not reported | partial, % of scores below full")
for lab, keys in [(i, [(i, it) for it in M[i]]) for i in M] + [("All three instruments", allitems)]:
    v = [M[i][it][s] for i, it in keys for s in inc if M[i][it][s] is not None]
    nf, npart, nn = sum(x == 1 for x in v), sum(x == 0.5 for x in v), sum(x == 0 for x in v)
    print(f"    {lab:22} {len(v):5} {nf:5} {npart:5} {nn:5}  {half_up(npart / (npart + nn) * 100)}%")
_pp = sorted(((sum(M[i][it][s] == 0.5 for s in inc), i, it) for i, it in allitems), key=lambda x: -x[0])
show("Items partially reported in at least half of the trials", "; ".join(f"{i} {it} ({k})" for k, i, it in _pp if 2 * k >= N))
f2 = [M["TRIPOD-LLM"]["2f"][s] for s in inc]
show("Abstracts, name and version of the model (TRIPOD-LLM 2f): fully / partially / not reported",
     f"{sum(x == 1 for x in f2)} ({pct(sum(x == 1 for x in f2), N)}%) / {sum(x == 0.5 for x in f2)} / {sum(x == 0 for x in f2)}")
c6 = np.array([M["TRIPOD-LLM"]["6c"][s] == 1 for s in inc]); k3 = vid.astype(int) + acc.astype(int) + c6.astype(int)
show("How text was generated fully reported (TRIPOD-LLM 6c)", int(c6.sum()))
show("Elements needed to re-run the model (version identifier, access date, 6c): three / two / one / none",
     f"{int((k3 == 3).sum())} / {int((k3 == 2).sum())} / {int((k3 == 1).sum())} / {int((k3 == 0).sum())} ({pct(int((k3 == 0).sum()), N)}%)")


# ------------------------------------------------------------------------------------------------ patient-relevant primary outcome
section("Patient-relevant primary outcome in live clinical care (Results, harms and oversight)")


def patient_relevant(s):   # Codebook: health state, symptom, function, survival, safety event or patient-reported experience of care
    m = re.match(r"(Yes|No)\b", str(C[s]["Patient_relevant_primary_outcome"]).strip(), re.I)
    return m.group(1).capitalize() if m else "Not recorded"


prl = collections.Counter(patient_relevant(s) for s in live); pry = [s for s in live if patient_relevant(s) == "Yes"]
show("Live clinical care: patient-relevant primary outcome yes / no", f"{prl['Yes']} / {prl['No']} (of {NL})")
show("  of these (yes): version identifier; access date; both", f"{sum(V(s) for s in pry)}; {sum(AC(s) for s in pry)}; {sum(V(s) and AC(s) for s in pry)}")
show("  of these (yes): harms outcome prespecified (yes)", sum(A[s]["Harms_prespecified"] == "Yes" for s in pry))
show("  of these (yes): every model evaluated withdrawn", sum(A[s]["All_models_withdrawn"] == "Yes" for s in pry))


# ------------------------------------------------------------------------------------------------ exploratory analyses defined after data collection
section("Exploratory analyses defined after data collection (Results; Supplementary Appendix 18)")


def sheet_rows(name):
    rows = list(wb[name].iter_rows(values_only=True)); return [dict(zip(rows[3], r)) for r in rows[4:] if r[0]]


def by_care(ids, cond):
    a = [s for s in ids if cond(s)]; lv = [s for s in a if s in live]
    return f"{prop(len(a), len(ids))}; live care {prop(len(lv), NL)}; other {prop(len(a) - len(lv), N - NL)}"


# replicability: C1 to C3 from the coded values; tiers recomputed from the components
RP = {r["Study_ID"]: r for r in sheet_rows("Replicability")}
assert list(RP) == inc
yes = lambda v: str(v).startswith("Yes")
for s in inc:
    assert (RP[s]["C1_version_identifier"] == "Yes") == V(s)
    assert (RP[s]["C2_inference_parameters"] == "Yes") == yes(C[s]["Inference_params_reported"])
    assert (RP[s]["C3_full_prompt"] == "Yes") == yes(C[s]["Full_prompt_available"])


def tier(s, relaxed=False, at_pub=False):
    r = RP[s]; c1 = r["C1_version_identifier"] == "Yes"
    ok = (c1 or (relaxed and r["Named_models"] != "None")) and r["C2_inference_parameters"] == "Yes" and r["C3_full_prompt"] == "Yes" \
        and (r["C4_applies"] == "No" or r["C4_architecture_described"] == "Yes")
    if r["Route"] in ("Consumer application", "Not reported") or not ok: return "C"   # a reported route other than the consumer application
    col = ("Exact" if c1 else "Named") + ("_obtainable_at_publication" if at_pub else "_obtainable_2026_08_20")
    return "A" if r[col] == "Yes" else "B"


TP = {s: tier(s) for s in inc}; TR = {s: tier(s, relaxed=True) for s in inc}
assert all(TP[s] == RP[s]["Tier"] and TR[s] == RP[s]["Tier_relaxed_C1"] for s in inc)
for t_ in "ABC": show(f"Replicability tier {t_}", by_care(inc, lambda s: TP[s] == t_))
show("Tier A trials", "; ".join(f"{s} ({RP[s]['Exact_models']})" for s in inc if TP[s] == "A"))
for lab, col in (("C1 version identifier", "C1_version_identifier"), ("C2 inference parameters", "C2_inference_parameters"), ("C3 full prompt", "C3_full_prompt")):
    show(lab, by_care(inc, lambda s: RP[s][col] == "Yes"))
c4 = [s for s in inc if RP[s]["C4_applies"] == "Yes"]; c4l = [s for s in c4 if s in live]; c4o = [s for s in c4 if s not in live]
k4 = lambda ids: sum(RP[s]["C4_architecture_described"] == "Yes" for s in ids)
show("C4 architecture described, of trials using a wrapper, retrieval or tools", f"{prop(k4(c4), len(c4))}; live care {prop(k4(c4l), len(c4l))}; other {prop(k4(c4o), len(c4o))}")
show("Reported route other than the consumer application", by_care(inc, lambda s: RP[s]["Route"] not in ("Consumer application", "Not reported")))
show("Relaxed C1 tier A", by_care(inc, lambda s: TR[s] == "A"))
show("Route: consumer application / embedded wrapper / API / local open weights / not reported",
     " / ".join(str(sum(RP[s]["Route"] == k for s in inc)) for k in ("Consumer application", "Embedded wrapper", "API", "Local open weights", "Not reported")))
show("Relaxed C1 (any named model): tier A; tier B", f"{prop(sum(TR[s] == 'A' for s in inc), N)}; {prop(sum(TR[s] == 'B' for s in inc), N)}")
show("Obtainability judged at publication: trials changing tier", sum(tier(s, at_pub=True) != TP[s] for s in inc) + sum(tier(s, True, True) != TR[s] for s in inc))

# intervention stability: classes recomputed from the routes, periods and the dated vendor changes
VC = {r["Change_ID"]: r for r in sheet_rows("Vendor_changes")}
ST = {r["Study_ID"]: r for r in sheet_rows("Stability")}
assert list(ST) == inc
D_ = datetime.date.fromisoformat


def in_period(r, news):
    if r["Model_matchable"] != "Yes": return []
    return sorted((i for i, v in VC.items() if r["Name_matched"] in v["Applies_to"].split("; ") and (news or not v["Documentation"].startswith("News"))
                   and D_(r["Period_start"]) < D_(v["Date"]) <= D_(r["Period_end"])), key=lambda i: (VC[i]["Date"], i))


def stability(s, news=False):
    r = ST[s]
    if r["Change_reported_by_authors"] != "None": return "Changed"
    if s == "D01620": return "Not determinable"          # the design updates the locally hosted model; the variant deployed is not stated
    if r["Route_fixed_by_design"] == "Yes" or r["Exposure"].endswith("on one occasion"): return "Fixed"
    if r["Model_matchable"] != "Yes": return "Not determinable"
    return "Changed" if in_period(r, news) else "Floating, no documented change"


for s in inc:
    for news, col, cc in ((False, "Vendor_changes_in_period", "Stability"), (True, "Vendor_changes_in_period_with_news", "Stability_with_news")):
        assert ("; ".join(in_period(ST[s], news)) or "None") == ST[s][col] and stability(s, news) == ST[s][cc], (s, col)
SP_ = {s: stability(s) for s in inc}
fixed_route = [s for s in inc if ST[s]["Route_fixed_by_design"] == "Yes"]
show("Route fixed by design (pinned snapshot, single-version model, hosted weights); vendor-controlled or not reported", f"{prop(len(fixed_route), N)}; {prop(N - len(fixed_route), N)}")
show("Access routes", "; ".join(f"{k} {v}" for k, v in collections.Counter(ST[s]["Access_route"] for s in inc).most_common()))
for k in ("Fixed", "Changed", "Floating, no documented change", "Not determinable"): show(f"Stability: {k}", by_care(inc, lambda s: SP_[s] == k))
show("Changed: reported by the authors; documented vendor change only",
     f"{sum(ST[s]['Change_reported_by_authors'] != 'None' for s in inc)}; {sum(SP_[s] == 'Changed' and ST[s]['Change_reported_by_authors'] == 'None' for s in inc)}")
mf = [s for s in inc if ST[s]["Model_matchable"] == "Yes" and ST[s]["Exposure"] != "Outputs generated in advance on one occasion"
      and ST[s]["Route_fixed_by_design"] == "No" and ST[s]["Change_reported_by_authors"] == "None"
      and ST[s]["Access_route"] in ("Vendor consumer application", "Undated name through the vendor API")]
mfa = [s for s in inc if ST[s]["Model_matchable"] == "Yes" and ST[s]["Exposure"] != "Outputs generated in advance on one occasion"
       and ST[s]["Access_route"] in ("Vendor consumer application", "Undated name through the vendor API")]
_k = lambda ids: sum(SP_[s] == "Changed" for s in ids); _mfl = [s for s in mfa if s in live]; _mfo = [s for s in mfa if s not in live]
show("Consumer application or undated API name, matchable, over a dated period: changed",
     f"{prop(_k(mfa), len(mfa))}; live care {prop(_k(_mfl), len(_mfl))}; other {prop(_k(_mfo), len(_mfo))}")
show("Counting changes documented only in news reports: changed", prop(sum(stability(s, True) == "Changed" for s in inc), N))
gpt4o = [s for s in inc if ST[s]["Name_matched"] == "gpt-4o (API)"]
show("Trials calling the undated gpt-4o name; with the October 2, 2024 change in their period", f"{len(gpt4o)}; {sum('A1a' in ST[s]['Vendor_changes_in_period'] for s in gpt4o)}")

# registered versus reported model
RG = sheet_rows("Registry_check")
ct = [r for r in RG if r["Source"] == "ClinicalTrials.gov"]; asp = [r for r in RG if r["Source"] == "AsPredicted"]
show("ClinicalTrials.gov records read; naming a version / family / product only / none",
     f"{len(ct)}; " + " / ".join(str(sum(r['Registry_level'] == k for r in ct)) for k in ("Version", "Family", "Product", "None")))
show("Report more specific / same level / registry more specific",
     " / ".join(str(sum(r['Comparison'] == k for r in ct)) for k in ("Report more specific", "Same level", "Registry more specific")))
oth = [r for r in RG if r["Source"] in ("ISRCTN", "CRIS", "PACTR")]; osf = [r for r in RG if r["Source"] == "OSF"]
show("Other registry records read; naming a version / family / product only / none",
     f"{len(oth)}; " + " / ".join(str(sum(r['Registry_level'] == k for r in oth)) for k in ("Version", "Family", "Product", "None")))
show("AsPredicted preregistrations read; naming a version / family / product only / none",
     f"{len(asp)}; " + " / ".join(str(sum(r['Registry_level'] == k for r in asp)) for k in ("Version", "Family", "Product", "None")))
show("OSF preregistrations read (trials); naming a version / family / product only / none",
     f"{len(osf)}; " + " / ".join(str(sum(r['Registry_level'] == k for r in osf)) for k in ("Version", "Family", "Product", "None")))
show("All records read; naming a version; report more specific / same level / registry more specific",
     f"{len(RG)}; {sum(r['Registry_level'] == 'Version' for r in RG)}; "
     + " / ".join(str(sum(r['Comparison'] == k for r in RG)) for k in ("Report more specific", "Same level", "Registry more specific")))
show("Registration timing from the ClinicalTrials.gov records: prospective / retrospective / not established",
     " / ".join(str(sum(A[r['Study_ID']]['Prospectively_registered'] == k for r in ct)) for k in ("Prospective", "Retrospective", "Timing not established")))

# model retirement: Kaplan-Meier, time from publication to the retirement of every model evaluated, censored August 20, 2026
from statsmodels.duration.survfunc import SurvfuncRight, survdiff
MR = sheet_rows("Model_retirement"); CUT = datetime.date(2026, 8, 20); MO = 30.4375
assert len(MR) == sum(A[s]["Model_identification"] == "Model family named" for s in inc)


def km(col, rows):
    t, e = [], []
    for r in rows:
        p = D_(r["Publication_date"]); d = None if r[col] == "Not retired" else D_(r[col])
        if d is not None and d <= CUT: t.append(max(0.0, (d - p).days / MO)); e.append(1)
        else: t.append((CUT - p).days / MO); e.append(0)
    return np.array(t), np.array(e)


def km_median(t, e):
    sf = SurvfuncRight(t, e); lo, hi = sf.quantile_ci(0.5, alpha=0.05, method="cloglog")
    st_, sp_ = sf.surv_times, sf.surv_prob; med = float("nan")
    for i in range(len(st_)):     # where S(t) equals 0.5 exactly, the midpoint of that flat segment (as in R and SAS)
        if abs(sp_[i] - 0.5) < 1e-12: med = (st_[i] + st_[i + 1]) / 2 if i + 1 < len(st_) else float("nan"); break
        if sp_[i] < 0.5: med = st_[i]; break
    f = lambda x: "not reached" if x is None or not np.isfinite(x) else half_up(x)
    return f"{f(med)}{'' if f(med) == 'not reached' else ' months'} (95% CI {f(lo)} to {f(hi)})"


for col, lab in (("All_models_retired", "every model, consumer application or API, whichever first"), ("All_models_retired_by_route", "dated by access route")):
    t, e = km(col, MR); g = np.array([r["Live_clinical_care"] == "Yes" for r in MR])
    show(f"Median time from publication to retirement ({lab})", km_median(t, e))
    show("  live care; other; log-rank", f"{km_median(t[g], e[g])}; {km_median(t[~g], e[~g])}; {pval(survdiff(t, e, g.astype(int))[1])}")
byp = lambda rows: sum(r["All_models_retired"] != "Not retired" and D_(r["All_models_retired"]) <= D_(r["Publication_date"]) for r in rows)
MRL = [r for r in MR if r["Live_clinical_care"] == "Yes"]; MRO = [r for r in MR if r["Live_clinical_care"] != "Yes"]
show("Every model retired by publication: all; live care; other", f"{prop(byp(MR), len(MR))}; {prop(byp(MRL), len(MRL))}; {prop(byp(MRO), len(MRO))}")
age_s = lambda rows: [(D_(r["Trial_start"]) - D_(r["Latest_release_by_start"])).days / MO for r in rows if r["Trial_start"] != "Not reported"]
age_p = lambda rows: [(D_(r["Publication_date"]) - D_(r["Latest_release_by_publication"])).days / MO for r in rows]
mq = lambda v: mqi(np.array(v)).replace("%", "") + f", {len(v)} trials"
show("Model age at trial start (months), median (IQR): all; live care; other", f"{mq(age_s(MR))}; {mq(age_s(MRL))}; {mq(age_s(MRO))}")
show("Model age at publication (months), median (IQR): all; live care; other", f"{mq(age_p(MR))}; {mq(age_p(MRL))}; {mq(age_p(MRO))}")
