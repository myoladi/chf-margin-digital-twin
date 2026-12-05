# extract_psbt_public.py  Regenerate the PSBT inputs of run_r3_bundle_psbt.m from the
# two PUBLIC OECD/NEA benchmark reports (no measured data are redistributed with this code):
#   Volume I  : OECD/NRC Benchmark Based on NUPEC PWR Subchannel and Bundle Tests (PSBT),
#               Volume I: Experimental Database and Final Problem Specifications (2012)
#               https://www.oecd-nea.org/science/docs/2012/nsc-doc2012-1.pdf
#   Volume III: OECD/NRC PSBT Benchmark, Volume III: Departure from Nucleate Boiling
#               (DNB) Phase II results, NEA/NSC/R(2015)7
#               https://www.oecd-nea.org/science/docs/2015/nsc-r2015-7.pdf
# Usage:
#   python extract_psbt_public.py <Volume_I.pdf> <Volume_III.pdf> [out_dir]
# Output (out_dir, default ../data/psbt):
#   psbt_dnb_conditions.csv   test conditions of every steady state DNB test (Vol I Tables 50 to 55)
#   psbt_exercise_cases.txt   identities of the 64 exercise cases (Vol III Table 3.3.1-1 and Table AII-1,
#                             plus the highlighted rows of Vol I Tables 51 and 52 for series 2 and 3)
#   psbt_case_coverage.csv    which participant submitted which case (Vol III Table AII-1, read with the
#                             cell positions so that empty cells are resolved to the right column)
#   psbt_measured_sets.json   measured DNB power of every exercise case and every participant prediction,
#                             read from the vector graphics of Vol III Figures AII-1 to AII-6 (unlabeled
#                             within a series: axis tick labels and marker centroids are read from the
#                             drawing objects; the marker style of each point is mapped to the participant
#                             through the figure legend). A cluster that holds two coincident cases is split
#                             into "slots" whose participant sets follow the marker multiplicities.
#                             The original measured data remain subject to the NEA data agreement; this
#                             script only reads what the public figures show.
# Requires PyMuPDF (pip install pymupdf).
import sys, os, re, csv, json
from collections import Counter
import fitz

LEGEND_NAMES = ("CEA-Grenoble", "CEA-Saclay", "EDF", "KTH", "KAERI", "KIT", "PSI", "McMaster")
TABLE_NAMES = ("CEA-Grenoble", "CEA-Saclay", "EDF", "KAERI", "KIT", "PSI", "McMaster")

def series_conditions(v1):
    rows, series = {}, None
    for i in range(88, 102):                                   # Vol I pages 88 to 101 (Tables 50 to 55)
        t = v1[i - 1].get_text()
        m = re.search(r"Test Conditions for Steady-State DNB Test Series (\d+)", t)
        if m: series = m.group(1)
        if series is None: continue
        flat = " ".join(t.split())
        for tid, P, G, Tin in re.findall(r"(\d{2}-[0-9A-Z]{4})\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)", flat):
            rows.setdefault(tid, (series, float(P), float(G), float(Tin)))
    return rows

def highlighted_ids(v1):
    """Grey cell fill (0.75 grey) marks the exercise cases in Vol I Tables 50 to 55."""
    filled = {}
    for pno in range(88, 102):
        page = v1[pno - 1]
        rects = [d["rect"] for d in page.get_drawings()
                 if d.get("fill") and str(d.get("fill")).startswith("(0.752") and 20 < d["rect"].width < 200 and 5 < d["rect"].height < 25]
        for w in page.get_text("words"):
            if re.fullmatch(r"\d{2}-[0-9A-Z]{4}", w[4]):
                cx, cy = (w[0] + w[2]) / 2, (w[1] + w[3]) / 2
                if any(r.x0 <= cx <= r.x1 and r.y0 <= cy <= r.y1 for r in rects):
                    filled.setdefault(w[4][:2], []).append(w[4])
    return filled

def coverage_table(v3):
    """Vol III Table AII-1 (page 87): participant submissions per case, resolved by cell x position."""
    page = v3[86]; words = page.get_text("words")
    hdr = {}
    for w in words:
        if w[4] in TABLE_NAMES + ("Measured",): hdr.setdefault(w[4], (w[0] + w[2]) / 2)
    cols = sorted(hdr.items(), key=lambda t: t[1])
    rows = {}
    for w in words:
        if re.fullmatch(r"\d{2}-[0-9A-Z]{4}", w[4]): rows[w[4]] = (w[1] + w[3]) / 2
    cov = {}
    for tid, cy in rows.items():
        present = {}
        for c in [w for w in words if abs((w[1] + w[3]) / 2 - cy) < 4 and w[4] in ("central", "peripheral", "n/a")]:
            cx = (c[0] + c[2]) / 2; col = min(cols, key=lambda t: abs(t[1] - cx))[0]; present[col] = c[4]
        cov[tid] = {p: int(present.get(p) in ("central", "peripheral")) for p in TABLE_NAMES}
        cov[tid]["Measured"] = present.get("Measured", "")
    return cov

def legend_styles(page):
    """Marker style (fill, colour, number of path items) of each participant from the figure legend."""
    dr = [x for x in page.get_drawings() if 0.5 < x["rect"].width < 9 and 0.5 < x["rect"].height < 9]
    legend = {}
    for w in page.get_text("words"):
        if w[4] in LEGEND_NAMES and w[0] > 300 and w[4] not in legend.values():
            cy = (w[1] + w[3]) / 2
            near = [x for x in dr if abs((x["rect"].y0 + x["rect"].y1) / 2 - cy) < 4 and w[0] - 30 < x["rect"].x0 < w[0]]
            if near:
                x = near[0]; legend[(str(x.get("fill")), str(x.get("color")), len(x["items"]))] = w[4]
    return legend

def measured_sets(v3):
    series_by_page = {82: ["0", "2"], 83: ["3", "4"], 84: ["8", "13"]}   # Figures AII-1 to AII-6
    out = {}
    for pno, series in series_by_page.items():
        page = v3[pno - 1]; legend = legend_styles(page)
        words = [(w[4], w[0], w[1], w[2], w[3]) for w in page.get_text("words") if re.fullmatch(r"\d+\.\d", w[4])]
        rows = {}
        for lab, x0, y0, x1, y1 in words: rows.setdefault(round(y0), []).append((float(lab), (x0 + x1) / 2))
        xrows = sorted([(y, sorted(v)) for y, v in rows.items() if len(v) >= 5], key=lambda t: t[0])
        cols = {}
        for lab, x0, y0, x1, y1 in words: cols.setdefault(round(x1), []).append((float(lab), (y0 + y1) / 2))
        ycols = sorted([(x, sorted(v)) for x, v in cols.items() if len(v) >= 5], key=lambda t: t[0])
        small = [d for d in page.get_drawings() if 0.5 < d["rect"].width < 9 and 0.5 < d["rect"].height < 9]
        prev_base = 0
        for k, (ybase, xt) in enumerate(xrows[:2]):
            cand = [c for c in ycols if all(prev_base < yc < ybase for _, yc in c[1])]
            yc = cand[0] if cand else ycols[k]
            prev_base = ybase
            (v0, px0), (v1, px1) = xt[0], xt[-1]; (w0, py0), (w1, py1) = yc[1][0], yc[1][-1]
            xmap = lambda px: v0 + (px - px0) * (v1 - v0) / (px1 - px0)
            ymap = lambda py: w0 + (py - py0) * (w1 - w0) / (py1 - py0)
            ylo, yhi = min(py0, py1) - 8, max(py0, py1) + 8
            pts = []
            for d in small:
                cx = d["rect"].x0 + d["rect"].width / 2; cy = d["rect"].y0 + d["rect"].height / 2
                if px0 - 8 <= cx <= px1 + 8 and ylo <= cy <= yhi:
                    name = legend.get((str(d.get("fill")), str(d.get("color")), len(d["items"])), "?")
                    pts.append((round(cx, 2), xmap(cx), ymap(cy), name))
            pts.sort()
            clusters = []
            for p in pts:
                if clusters and abs(p[0] - clusters[-1][-1][0]) < 0.6: clusters[-1].append(p)
                else: clusters.append([p])
            sizes = [len(cl) for cl in clusters if len(cl) >= 3]; med = sorted(sizes)[len(sizes) // 2] if sizes else 7
            cases = []
            for cl in clusters:
                if len(cl) < 3: continue
                names = [p[3] for p in cl]; m = max(1, round(len(cl) / med))
                cnt = Counter(names); slots = [[] for _ in range(m)]
                for nm, c in cnt.items():
                    for j in range(min(c, m)): slots[j].append(nm)
                cases.append({"measured_MW": round(sum(p[1] for p in cl) / len(cl), 3), "n_participants": len(cl),
                              "participant_MW": [round(p[2], 3) for p in cl], "participants": names,
                              "slots": [{"participants": sorted(sl)} for sl in slots]})
            out[series[k]] = {"x_axis": [v0, v1], "y_axis": [w0, w1], "cases": cases}
    return out

def main():
    if len(sys.argv) < 3:
        print("usage: extract_psbt_public.py <Volume_I.pdf> <Volume_III.pdf> [out_dir]"); sys.exit(1)
    v1 = fitz.open(sys.argv[1]); v3 = fitz.open(sys.argv[2])
    out_dir = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "psbt")
    os.makedirs(out_dir, exist_ok=True)
    rows = series_conditions(v1)
    with open(os.path.join(out_dir, "psbt_dnb_conditions.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["series", "test", "P_kgcm2a", "G_1e6kgm2hr", "Tin_C"])
        w.writerows([(v[0], k, v[1], v[2], v[3]) for k, v in sorted(rows.items())])
    filled = highlighted_ids(v1)
    aii1 = sorted(set(re.findall(r"\b(?:04|08|13)-[0-9A-Z]{4}\b", v3[86].get_text())))         # Vol III Table AII-1
    s0 = sorted(set(re.findall(r"\b00-\d{4}\b", v3[34].get_text())))                             # Vol III Table 3.3.1-1
    ex = sorted(set(s0) | set(filled.get("02", [])) | set(filled.get("03", [])) | set(aii1))
    open(os.path.join(out_dir, "psbt_exercise_cases.txt"), "w").write("\n".join(ex))
    cov = coverage_table(v3)
    with open(os.path.join(out_dir, "psbt_case_coverage.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["test"] + list(TABLE_NAMES) + ["Measured"])
        for tid in sorted(cov): w.writerow([tid] + [cov[tid][p] for p in TABLE_NAMES] + [cov[tid]["Measured"]])
    json.dump(measured_sets(v3), open(os.path.join(out_dir, "psbt_measured_sets.json"), "w"), indent=1)
    print(f"conditions {len(rows)} tests; exercise cases {len(ex)}; coverage rows {len(cov)}; measured sets written to {out_dir}")

if __name__ == "__main__":
    main()
