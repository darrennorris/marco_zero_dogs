#!/usr/bin/env python3
"""Automated invariant, synchronization, rendered-S1 audit, S1-reference validation,
and flexible-Hemingway prose checker for the marco_zero_dogs pipeline and PeerJ manuscript.

Usage:
    python3 check_sync.py --version v27 --zip peerj_unifap_reproducible_pipeline_v27.zip \
        [--docx PeerJ_Manuscript_...docx] \
        [--html peerj_supplemental_analysis_v27.html] \
        [--pdf peerj_supplemental_analysis_v27.pdf] \
        [--metrics out_rds/manuscript_metrics.json]
"""
import argparse
import json
import os
import re
import sys
import zipfile


CANONICAL_TITLE = "Free-Roaming Dogs Aggregate Near Anthropogenic Resources While Observed Daytime Space-Use Extent Remains Unexplained in a Human-Subsidized Landscape"

def check_r_balance(code: str, label: str):
    stack = []
    in_str = None
    in_comment = False
    esc = False
    line_no = 1
    for ch in code:
        if ch == "\n":
            line_no += 1
            in_comment = False
            esc = False
            continue
        if in_comment:
            continue
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == in_str:
                in_str = None
            continue
        if ch == "#":
            in_comment = True
            continue
        if ch in ('"', "'", "`"):
            in_str = ch
            continue
        if ch in "([{":
            stack.append((ch, line_no))
        elif ch in ")]}":
            match = {")": "(", "]": "[", "}": "{"}[ch]
            if not stack or stack[-1][0] != match:
                return f"{label}: unmatched '{ch}' at line {line_no}"
            stack.pop()
    if in_str:
        return f"{label}: unclosed string ({in_str})"
    if stack:
        return f"{label}: unclosed {stack[-1][0]} from line {stack[-1][1]}"
    return None


def split_sentences(text: str):
    """Split scientific prose into sentences without breaking on abbreviations or decimals."""
    t = text.strip()
    t = re.sub(r"^(Background|Methods|Results|Conclusions)\.\s+", "", t)
    prot = {
        r"\bet al\.": "et al<DOT>",
        r"\bvs\.": "vs<DOT>",
        r"\bFig\.": "Fig<DOT>",
        r"\bFigs\.": "Figs<DOT>",
        r"\be\.g\.": "e<DOT>g<DOT>",
        r"\bi\.e\.": "i<DOT>e<DOT>",
        r"\bspp\.": "spp<DOT>",
        r"\bsp\.": "sp<DOT>",
        r"\bapprox\.": "approx<DOT>",
        r"\bmin\.": "min<DOT>",
        r"\bmax\.": "max<DOT>",
        r"\bNo\.": "No<DOT>",
        r"\bv\.": "v<DOT>",
        r"\bU\.S\.": "U<DOT>S<DOT>",
        r"\bDr\.": "Dr<DOT>",
        r"\bSt\.": "St<DOT>",
        r"\bJan\.": "Jan<DOT>",
        r"\bFeb\.": "Feb<DOT>",
        r"\bAug\.": "Aug<DOT>",
        r"\bOct\.": "Oct<DOT>",
        r"\bNov\.": "Nov<DOT>",
        r"\bDec\.": "Dec<DOT>",
    }
    for pat, rep in prot.items():
        t = re.sub(pat, rep, t)
    t = re.sub(r"(\d)\.(\d)", r"\1<DOT>\2", t)
    t = re.sub(r"https?://\S+", lambda m: m.group(0).replace(".", "<DOT>"), t)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(\[“\"])", t)
    out = []
    for p in parts:
        s = p.replace("<DOT>", ".").strip()
        if s:
            out.append(s)
    return out


def is_body_prose_paragraph(idx: int, text: str) -> bool:
    """Return True for body prose paragraphs (Abstract through Conclusions),
    excluding frontmatter, headings, Figure/Table captions, and Keywords."""
    t = text.strip()
    if not t or idx < 10:
        return False
    if t in (
        "Abstract",
        "Introduction",
        "Materials and Methods",
        "Ethical Approval",
        "Results",
        "Discussion",
        "Conclusions",
        "Cross-Scale Ecological Synthesis",
        "Sensitivity and Robustness Checks",
    ):
        return False
    if re.match(r"^(Figure|Table)\s+\d+[:.]", t):
        return False
    if t.startswith("Keywords:"):
        return False
    if not t.endswith(".") and len(t.split()) <= 15:
        return False
    return True


def strip_code_blocks(qmd_text: str) -> str:
    """Remove YAML frontmatter and fenced R code blocks to isolate narrative prose."""
    t = re.sub(r"^---\n.*?\n---\n", "", qmd_text, count=1, flags=re.S)
    t = re.sub(r"```\{r[^\n]*\}.*?```", "", t, flags=re.S)
    return t


def check_s1_s2_prose_parity(s1_txt: str, s2_txt: str, errors: list):
    """Verify key shared prose paragraphs (Section 1-6 intros & sample-size funnel)
    have not drifted between curated S1 (vXX.qmd) and GitHub S2 (git.qmd)."""
    def _norm(ln: str) -> str:
        # S2 intentionally inserts Section 5.3 (diagnostic log) before Stage 6 (Section 5.4)
        return ln.strip().replace(
            "Section 5.3 prints the full building-level diagnostic log, and Section 5.4 reports",
            "Section 5.3 reports",
        )

    s1_prose = [_norm(ln) for ln in strip_code_blocks(s1_txt).splitlines() if len(ln.strip()) > 120]
    s2_prose_set = {_norm(ln) for ln in strip_code_blocks(s2_txt).splitlines() if len(ln.strip()) > 120}
    # Ignore Overview paragraph (intentionally differs between S1 PDF and S2 HTML) and mapview notes
    drift = []
    for ln in s1_prose:
        if any(k in ln for k in ("This curated **Supplemental Information S1**", "interactive `mapview`")):
            continue
        if ln not in s2_prose_set:
            drift.append(ln[:110])
    for d in drift:
        errors.append(f"S1 vs. S2 prose drift detected (line in S1 missing verbatim in S2): '{d}...'")


def check_rendered_s1(html_path: str, pdf_path: str, errors: list):
    """Audit rendered S1 HTML and PDF for numeric parity, console leaks, and banned terms.
    Returns (table_nums_set, fig_nums_set) discovered in HTML for manuscript reference validation.
    """
    from bs4 import BeautifulSoup

    table_nums = set()
    fig_nums = set()

    with open(html_path, "r", encoding="utf-8") as f:
        soup = BeautifulSoup(f.read(), "html.parser")
    html_text = soup.get_text("\n", strip=True)

    # Extract tables and figure indices from HTML
    html_tables = []
    for tbl in soup.find_all("table"):
        cap = tbl.find("caption")
        cap_txt = cap.get_text(" ", strip=True) if cap else ""
        if not cap_txt:
            parent = tbl.find_parent(["figure", "div"])
            if parent and parent.find("figcaption"):
                cap_txt = parent.find("figcaption").get_text(" ", strip=True)
        m = re.match(r"Table\s+S(\d+)", cap_txt)
        if m:
            table_nums.add(int(m.group(1)))
        rows = [[c.get_text(" ", strip=True) for c in tr.find_all(["th", "td"])] for tr in tbl.find_all("tr")]
        html_tables.append((cap_txt, rows))

    for fig in soup.find_all("figure"):
        fc = fig.find("figcaption")
        if fc and not fig.find("table"):
            m = re.match(r"Figure\s+S(\d+)", fc.get_text(" ", strip=True))
            if m:
                fig_nums.add(int(m.group(1)))

    # Banned terms and console leaks in rendered S1
    rendered_banned = [
        (r"Supplemental Material S1", "Supplemental Material S1"),
        (r"RStudioGD", "RStudioGD stray device output"),
        (r"zonas_wgs=|study_poly_wgs=|quad_fig1_wgs=", "raw R console object leak"),
        (r"route-effort and zone checks", "removed zone-check reference"),
        (r"1,093 sightings|1,019 sightings|1,009 sightings", "stale pre-filter sighting count"),
        (r"\bnon-puppy\b", "non-puppy terminology"),
        (r"Centroids In Window", "Centroids In Window terminology"),
        (r"proportional occupancy", "proportional occupancy terminology"),
    ]
    for pat, lbl in rendered_banned:
        if re.search(pat, html_text, re.I):
            errors.append(f"Rendered S1 HTML contains forbidden artifact ({lbl}): {html_path}")

    if pdf_path:
        import pypdf
        reader = pypdf.PdfReader(pdf_path)
        pdf_text = "\n".join(page.extract_text() or "" for page in reader.pages)
        norm_pdf = re.sub(r"\s+", " ", pdf_text)

        for pat, lbl in rendered_banned:
            if re.search(pat, pdf_text, re.I):
                errors.append(f"Rendered S1 PDF contains forbidden artifact ({lbl}): {pdf_path}")

        # Verify 100% numeric token parity across every HTML table vs PDF text
        mismatched_tables = []
        for cap_txt, rows in html_tables:
            nums = set()
            for r in rows[1:]:
                for c in r:
                    nums.update(re.findall(r"-?\d+\.\d+|-?\d{2,}", c))
            missing = [n for n in nums if n not in norm_pdf]
            if missing:
                mismatched_tables.append((cap_txt[:50], missing[:5]))
        if mismatched_tables:
            for cap_s, miss in mismatched_tables:
                errors.append(f"Rendered S1 HTML vs. PDF numeric mismatch in '{cap_s}': missing {miss}")
        print(
            f"Rendered S1 Audit: {len(html_tables)} tables (S1-S{max(table_nums) if table_nums else 0}), "
            f"{len(fig_nums)} figures (S1-S{max(fig_nums) if fig_nums else 0}), "
            f"{len(reader.pages)} PDF pages, {len(mismatched_tables)} table mismatches"
        )
    else:
        print(
            f"Rendered S1 HTML Audit: {len(html_tables)} tables (S1-S{max(table_nums) if table_nums else 0}), "
            f"{len(fig_nums)} figures (S1-S{max(fig_nums) if fig_nums else 0})"
        )

    return table_nums, fig_nums


def check_manuscript(docx_path: str, errors: list, warnings: list,
                     valid_s1_tables: set = None, valid_s1_figs: set = None,
                     metrics_path: str = None):
    import docx

    base_docx = os.path.basename(docx_path).lower()
    for bad_tag in ("_final", "_peerjready"):
        if bad_tag in base_docx:
            errors.append(f"DOCX filename uses premature readiness label ('{bad_tag}'): {docx_path}")

    doc = docx.Document(docx_path)
    body_paras = []
    prose_paras = []
    in_statements = False

    for i, p in enumerate(doc.paragraphs):
        t = p.text.strip()
        if t == "References":
            break
        if t == "Acknowledgements and Statements":
            in_statements = True
        body_paras.append((i, t))
        if not in_statements and is_body_prose_paragraph(i, t):
            prose_paras.append((i, t))

    full_body_text = "\n".join(t for _, t in body_paras)
    table_text = []
    for tbl in doc.tables:
        for row in tbl.rows:
            for cell in row.cells:
                table_text.append(cell.text.strip())
    full_text = full_body_text + "\n" + "\n".join(table_text)

    # 0. Canonical title check
    title_paras = [t for _, t in body_paras[:5] if t.startswith("Title:") or CANONICAL_TITLE in t]
    if not any(CANONICAL_TITLE in t for t in title_paras):
        errors.append(f"DOCX title does not match CANONICAL_TITLE ('{CANONICAL_TITLE}')")

    # 1. Abstract limits
    abs_paras = [
        t for _, t in body_paras
        if any(t.startswith(k) for k in ("Background.", "Methods.", "Results.", "Conclusions."))
    ][:4]
    abs_txt = " ".join(abs_paras)
    abs_words = len(abs_txt.split())
    abs_chars = len(abs_txt)
    print(f"Manuscript Abstract: {abs_words} words, {abs_chars} chars (PeerJ limit: 500w / 3000c)")
    if abs_words > 500 or abs_chars > 3000:
        errors.append(f"Abstract exceeds PeerJ limit ({abs_words}w, {abs_chars}c)")

    if "photo-ID" in abs_txt and "photographic individual identification" not in abs_txt.lower():
        errors.append("Abstract uses 'photo-ID' without defining 'photographic individual identification (photo-ID)'")

    # 2. Controlled vocabulary & banned labels/phrases
    banned_terms = [
        "within-campus range",
        "home range",
        "resource selection function",
        "strip-restricted",
        "0.500–0.550",
        "0.500-0.550",
        "Major Comment",
        "Minor Comment",
        "Supplemental Material S1",
        "full domain",
        "full-domain",
        "social cohesion",
        "thermoregulation",
        "complementary analysis",
        "additional analyses revealed",
        "Robustness:",
        "below, we examine",
        "crucially, however",
        "a central finding of this study",
        "synthesizing across",
        "finally, our results underscore",
    ]
    lower_full = full_text.lower()
    for bad in banned_terms:
        if bad.lower() in lower_full:
            errors.append(f"Manuscript contains banned term/phrase: '{bad}'")

    if re.search(r"\bunderscore[sd]?\b", lower_full):
        errors.append("Manuscript contains banned AI verb 'underscore(s/d)'")

    openers = [t.split(",")[0].strip().lower() for _, t in prose_paras if "," in t]
    if all(w in openers for w in ("locally", "regionally", "globally")):
        errors.append("Discussion uses mechanical 'Locally, / Regionally, / Globally,' paragraph openers")

    for i, t in body_paras:
        if "corridor" in t.lower():
            if not any(
                arch in t.lower()
                for arch in ("ground-floor", "covered passageway", "covered entrance", "academic buildings", "roof overhang")
            ):
                warnings.append(f"Check 'corridor' in manuscript P{i}: {t[:110]}")

    # 3. Pinpoint Supplemental Information S1 citations & existence check against rendered S1
    non_stmt_text = [
        (i, t) for i, t in body_paras
        if i < next((j for j, x in body_paras if x == "Acknowledgements and Statements"), len(body_paras))
    ]
    for i, t in non_stmt_text:
        for m in re.finditer(r"Supplemental Information S1", t):
            window = t[max(0, m.start() - 60): min(len(t), m.end() + 60)]
            if not re.search(r"(Tables?\s+S\d+|Figs?\.?\s*S\d+|Sections?\s+\d+|Overview)", window):
                errors.append(f"Generic 'Supplemental Information S1' without pinpoint Table/Fig/Section in P{i}: ...{window}...")

    if valid_s1_tables:
        for m in re.finditer(r"Tables?\s+S(\d+)(?:[\u2013\-]S?(\d+))?", full_text):
            t_start = int(m.group(1))
            t_end = int(m.group(2)) if m.group(2) else t_start
            for tn in range(t_start, t_end + 1):
                if tn not in valid_s1_tables:
                    errors.append(f"Manuscript cites Table S{tn}, which does not exist in rendered S1 (valid: S1-S{max(valid_s1_tables)})")
    if valid_s1_figs:
        for m in re.finditer(r"Figs?\.?\s*S(\d+)(?:[\u2013\-]S?(\d+))?", full_text):
            f_start = int(m.group(1))
            f_end = int(m.group(2)) if m.group(2) else f_start
            for fn in range(f_start, f_end + 1):
                if fn not in valid_s1_figs:
                    errors.append(f"Manuscript cites Fig. S{fn}, which does not exist in rendered S1 (valid: S1-S{max(valid_s1_figs)})")

    # 4. Optional JSON-to-DOCX metrics cross-check
    if metrics_path:
        with open(metrics_path, "r", encoding="utf-8") as mf:
            metrics = json.load(mf)
        for key, val in metrics.items():
            sval = str(val)
            if sval not in full_text:
                errors.append(f"Manuscript missing expected pipeline metric '{key}': {sval}")

    # 5. Flexible Hemingway prose checks (body prose only)
    all_sents = []
    over_28 = []
    band_10_20 = 0
    band_21_28 = 0
    under_10 = 0
    max_w = 0

    for i, t in prose_paras:
        p_wc = len(t.split())
        if p_wc > 200:
            errors.append(f"Body paragraph P{i} exceeds 200-word cap ({p_wc} words)")

        for pm in re.finditer(r"\([^)]*\[[^\]]+\][^)]*\)", t):
            frag = pm.group(0)
            inner_brackets = re.findall(r"\[([^\]]+)\]", frag)
            for ib in inner_brackets:
                if not re.match(r"^[−\-0-9.,\s]+$", ib):
                    errors.append(f"Nested non-CI brackets inside parentheses in P{i}: {frag[:90]}")

        sents = split_sentences(t)
        for s in sents:
            wc = len(s.split())
            all_sents.append((i, wc, s))
            if wc > max_w:
                max_w = wc
            if wc < 10:
                under_10 += 1
            elif wc <= 20:
                band_10_20 += 1
            elif wc <= 28:
                band_21_28 += 1
            else:
                over_28.append((i, wc, s))

    total_s = len(all_sents)
    mean_w = sum(wc for _, wc, _ in all_sents) / total_s if total_s else 0.0
    pct_ideal = (100.0 * band_10_20 / total_s) if total_s else 0.0
    pct_perm = (100.0 * band_21_28 / total_s) if total_s else 0.0
    pct_short = (100.0 * under_10 / total_s) if total_s else 0.0
    print(
        f"Prose Hemingway Metrics ({total_s} body sentences): "
        f"mean={mean_w:.1f}w, max={max_w}w | "
        f"<10w: {under_10} ({pct_short:.1f}%), "
        f"10-20w (ideal): {band_10_20} ({pct_ideal:.1f}%), "
        f"21-28w (permissible): {band_21_28} ({pct_perm:.1f}%), "
        f">28w (over limit): {len(over_28)}"
    )
    for i, wc, s in over_28:
        errors.append(f"Sentence >28 words ({wc}w) in P{i}: {s[:100]}...")
    if pct_perm > 35.0:
        warnings.append(f"High share of 21-28w sentences ({pct_perm:.1f}%); aim to keep 21-28w occasional (<=35%)")

    # 6. Verify all 6 required tempering statistics are present in manuscript
    required_tempering = [
        ("Permanent-outlet RSS w/ route proximity (1.15, p=0.124)", ["1.15", "0.124"]),
        ("Full-period spatial-filtered quadrat IRR (0.78, p=0.183)", ["0.78", "0.183"]),
        ("2D medoid route vs daily-food slope (-0.226 vs -0.025)", ["0.226", "0.025"]),
        ("Matched-building exposure balance (KS p=0.052; 0.101 vs 0.087)", ["0.052", "0.101", "0.087"]),
        ("Un-offset building free-exposure coeff (30.3 [5.3, 174.7])", ["30.3", "5.3", "174.7"]),
        ("Opposite-sign static permanent-outlet dispersion (-0.78, p=0.006)", ["0.78", "0.006"]),
    ]
    for label, tokens in required_tempering:
        if not all(tok in full_text for tok in tokens):
            errors.append(f"Missing required tempering value: {label}")

    # 7. Single-home check: warn if raw tempering p-values are pasted >2 times in body prose
    prose_concat = "\n".join(t for _, t in prose_paras)
    for stat_pat, lbl in [
        (r"KS\s+p\s*=\s*0\.052", "KS p = 0.052"),
        (r"p\s*=\s*0\.183", "p = 0.183"),
        (r"p\s*=\s*0\.124", "p = 0.124"),
        (r"p\s*=\s*0\.006", "p = 0.006"),
    ]:
        cnt = len(re.findall(stat_pat, prose_concat))
        if cnt > 2:
            warnings.append(f"Tempering stat '{lbl}' repeated {cnt} times in body prose (target <=2; keep single-home)")

    # 8. Table 5 scannability check
    if len(doc.tables) >= 5:
        t5 = doc.tables[4]
        for ri, row in enumerate(t5.rows):
            if ri == 0:
                continue
            for ci, cell in enumerate(row.cells):
                cwc = len(cell.text.split())
                if cwc > 40:
                    warnings.append(f"Table 5 R{ri}C{ci} is dense ({cwc} words; aim <=40w for scannability)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True, help="Expected pipeline version tag, e.g. v27")
    ap.add_argument("--zip", required=True, help="Path to pipeline zip archive")
    ap.add_argument("--docx", default=None, help="Optional path to manuscript .docx")
    ap.add_argument("--html", default=None, help="Optional path to rendered S1 .html")
    ap.add_argument("--pdf", default=None, help="Optional path to rendered S1 .pdf")
    ap.add_argument("--metrics", default=None, help="Optional path to exported manuscript_metrics.json")
    args = ap.parse_args()

    ver = args.version
    errors = []
    warnings = []

    if "_final" in os.path.basename(args.zip).lower():
        errors.append(f"ZIP filename must use sequential versioning, not '_final': {args.zip}")

    with zipfile.ZipFile(args.zip, "r") as z:
        names = z.namelist()
        expected_s1 = f"peerj_supplemental_analysis_{ver}.qmd"
        expected_s2 = "peerj_supplemental_analysis_git.qmd"
        for req in [expected_s1, expected_s2, "README.md", "PROJECT_INVARIANTS.md", "R/run_all.R"]:
            if req not in names:
                errors.append(f"Missing required member in ZIP: {req}")

        readme = z.read("README.md").decode("utf-8") if "README.md" in names else ""
        s1 = z.read(expected_s1).decode("utf-8") if expected_s1 in names else ""
        s2 = z.read(expected_s2).decode("utf-8") if expected_s2 in names else ""
        run_all = z.read("R/run_all.R").decode("utf-8") if "R/run_all.R" in names else ""

        # 1. Version sync across README, S1, S2, run_all.R
        if expected_s1 not in readme:
            errors.append(f"README.md does not reference {expected_s1}")
        if expected_s2 not in readme:
            errors.append(f"README.md does not reference {expected_s2}")
        if "10.5281/zenodo.25610948" not in readme:
            errors.append("README.md missing Zenodo DOI badge (10.5281/zenodo.25610948)")
        if "Not distributed publicly" in readme:
            errors.append("README.md still contains removed 'Not distributed publicly' disclaimer")
        if f"Pipeline Version {ver}" not in s2:
            errors.append(f"{expected_s2} missing 'Pipeline Version {ver}' in subtitle")
        if expected_s1 not in run_all:
            errors.append(f"R/run_all.R does not reference {expected_s1}")
        helpers_r = z.read("R/00_helpers.R").decode("utf-8") if "R/00_helpers.R" in names else ""
        invariants_md = z.read("PROJECT_INVARIANTS.md").decode("utf-8") if "PROJECT_INVARIANTS.md" in names else ""
        if f'MANUSCRIPT_TITLE <- "{CANONICAL_TITLE}"' not in helpers_r:
            errors.append("R/00_helpers.R missing canonical MANUSCRIPT_TITLE constant")
        if f"# {CANONICAL_TITLE}" not in readme:
            errors.append("README.md H1 heading does not match CANONICAL_TITLE")
        if CANONICAL_TITLE not in invariants_md:
            errors.append("PROJECT_INVARIANTS.md does not lock CANONICAL_TITLE")
        if CANONICAL_TITLE not in s1:
            errors.append(f"{expected_s1} does not contain CANONICAL_TITLE")
        if CANONICAL_TITLE not in s2:
            errors.append(f"{expected_s2} does not contain CANONICAL_TITLE")

        # 2. Check both QMDs for R syntax balance, banned artifacts, & S1/S2 prose parity
        for qname, qtxt in [(expected_s1, s1), (expected_s2, s2)]:
            chunks = list(re.finditer(r"```\{r[^\n]*\}\n(.*?)```", qtxt, re.S))
            for idx, m in enumerate(chunks, 1):
                code = m.group(1)
                lbl_m = re.search(r"#\|\s*label:\s*(\S+)", code)
                lbl = lbl_m.group(1) if lbl_m else f"chunk_{idx}"
                err = check_r_balance(code, f"{qname}:{lbl}")
                if err:
                    errors.append(err)
            for bad in [
                "Major Comment",
                "Minor Comment",
                "proportional occupancy",
                "Restructured manuscript",
                "see static diagnostic map above",
                "within-campus range",
                "Supplemental Material S1",
                "1,093 sightings",
                "1,019 sightings",
                "1,009 sightings",
                "route-effort and zone checks",
            ]:
                if bad in qtxt:
                    errors.append(f"{qname} contains banned artifact: '{bad}'")
            # Check for non-puppy outside clean_s1_labels() gsub line
            for ln_no, ln in enumerate(qtxt.splitlines(), 1):
                if "non-puppy" in ln.lower() and "gsub(" not in ln:
                    errors.append(f"{qname}:{ln_no} contains banned term 'non-puppy'")

        if s1 and s2:
            check_s1_s2_prose_parity(s1, s2, errors)

        # 3. Check R/*.R scripts for syntax balance, legacy effort/zone artifacts, and controlled vocabulary
        for fn in names:
            if fn.endswith(".R"):
                rc = z.read(fn).decode("utf-8")
                err = check_r_balance(rc, fn)
                if err:
                    errors.append(err)
                for bad_tok in ("distancia_percorrida_km", "zone_effort", "esforco_survey_zone", "zone_factor"):
                    if bad_tok in rc:
                        errors.append(f"{fn} contains removed single-observer/zone effort artifact: '{bad_tok}'")
                for ln_no, ln in enumerate(rc.splitlines(), 1):
                    if "Supplemental Material" in ln:
                        errors.append(f"{fn}:{ln_no} contains 'Supplemental Material' (use 'Supplemental Information')")
                    if "non-puppy" in ln.lower() and "gsub(" not in ln:
                        errors.append(f"{fn}:{ln_no} contains 'non-puppy' (use 'non-juvenile')")
        for qname, qtxt in [(expected_s1, s1), (expected_s2, s2)]:
            for bad_tok in ("zone_effort", "370.9", "zone-level survey effort"):
                if bad_tok in qtxt:
                    errors.append(f"{qname} contains removed single-observer/zone effort artifact: '{bad_tok}'")

    # 4. Optional rendered S1 HTML/PDF audit
    valid_s1_tables, valid_s1_figs = None, None
    if args.html:
        valid_s1_tables, valid_s1_figs = check_rendered_s1(args.html, args.pdf, errors)

    # 5. Optional manuscript .docx check
    if args.docx:
        check_manuscript(
            args.docx, errors, warnings,
            valid_s1_tables=valid_s1_tables,
            valid_s1_figs=valid_s1_figs,
            metrics_path=args.metrics,
        )

    if warnings:
        print("\nWARNINGS:")
        for w in warnings:
            print("  -", w)

    if errors:
        print(f"\nINVARIANT CHECK FAILED ({len(errors)} failures):")
        for e in errors:
            print("  [FAIL]", e)
        sys.exit(1)

    print(f"\nALL INVARIANT CHECKS PASSED for {ver}!")


if __name__ == "__main__":
    main()