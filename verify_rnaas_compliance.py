#!/usr/bin/env python3
"""
AAS RNAAS Manuscript Formatting & Release Portability Checker
=============================================================
Verifies that all AASTeX631 RNAAS manuscripts and bundled release files satisfy:
  1. \\documentclass[RNAAS]{aastex631} and no 'linenumbers' option
  2. Abstract <= 150 words; total words (stripped and raw) <= 1,500 words
  3. Exactly 1 display item (1 figure, 0 tables) and referenced figure PDF exists
  4. All \\citep/\\citet/\\citealt citation keys resolve to \\bibitem entries
  5. All JSON data files parse cleanly and release text files contain no
     machine-local absolute home-directory paths
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
MDIR = os.path.join(HERE, "manuscripts")
FDIR = os.path.join(HERE, "figures")

LOCAL_PATH_RE = re.compile(r"/(?:Users|home)/[^/\s]+")


def strip_tex_to_words(s):
    s = re.sub(r"%.*", " ", s)
    if r"\begin{document}" in s:
        s = s.split(r"\begin{document}", 1)[1]
    s = s.replace(r"\end{document}", " ")
    s = re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", " ", s)
    s = re.sub(r"\\(label|ref|citep|citealt|citet|affiliation|email|author)\{[^}]*\}", " CITEREF ", s)
    s = re.sub(r"\\(begin|end)\{[^}]*\}(\[[^\]]*\])?", " ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?", " ", s)
    s = re.sub(r"[{}~$^_\\]", " ", s)
    return [w for w in re.split(r"\s+", s.strip()) if re.search(r"[A-Za-z0-9]", w)]


def check_citations(fn, raw):
    defined = set(re.findall(r"\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}", raw))
    cited = set()
    for grp in re.findall(r"\\cite(?:p|t|alt|alp|author|year)\*?\{([^}]+)\}", raw):
        for key in grp.split(","):
            k = key.strip()
            if k:
                cited.add(k)
    missing = sorted(cited - defined)
    assert not missing, f"{fn}: undefined citation keys: {missing}"
    unused = sorted(defined - cited)
    assert not unused, f"{fn}: unused bibitem keys: {unused}"
    return len(defined)


def check_manuscript(fn):
    path = os.path.join(MDIR, fn)
    with open(path, encoding="utf-8") as fh:
        raw = fh.read()
    assert r"\documentclass[RNAAS]{aastex631}" in raw, f"{fn}: missing RNAAS class"
    assert "linenumbers" not in raw, f"{fn}: linenumbers prohibited in RNAAS"
    n_fig = len(re.findall(r"\\begin\{figure\*?\}", raw))
    n_tab = len(re.findall(r"\\begin\{(deluxetable|table)\*?\}", raw))
    assert n_fig == 1 and n_tab == 0, f"{fn}: RNAAS allows 1 figure OR 1 table (got figs={n_fig}, tabs={n_tab})"
    m_inc = re.search(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", raw)
    assert m_inc and os.path.isfile(os.path.join(FDIR, m_inc.group(1))), f"{fn}: missing figure"
    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", raw, flags=re.S)
    assert m_abs is not None, f"{fn}: missing abstract environment"
    abs_words = strip_tex_to_words(m_abs.group(1))
    tot_words = strip_tex_to_words(raw)
    raw_wc = len(raw.split())
    n_refs = check_citations(fn, raw)
    print(
        f"[PASS RNAAS] {fn}: abs={len(abs_words)}/150, stripped={len(tot_words)}/1500, "
        f"raw_wc={raw_wc}/1500, fig={n_fig}, tab={n_tab}, refs={n_refs}"
    )
    assert len(abs_words) <= 150 and len(tot_words) <= 1500 and raw_wc <= 1500


def check_release_portability():
    targets = [
        "README.md",
        "LICENSE",
        "CITATION.cff",
        "reproduce_all_findings.py",
        "manuscripts/rnaas_note1_gaia_dr4_bh_and_gating.tex",
        "manuscripts/rnaas_note2_gams_impostors_and_15_missed.tex",
        "catalogs/table1_bhoi_conf2_audit_29rows.csv",
        "catalogs/table2_gaia_dr4_gating_bias_108targets.csv",
        "catalogs/table3_gams_impostors_and_allsky_kills.csv",
        "catalogs/table4_15_zero_prior_art_and_wd_refutes.csv",
        "data/primary_refs/flag528_and_gams_rv_cleanroom.json",
        "data/primary_refs/remediated_novelty_gate_zero429.json",
    ]
    errs = []
    for rel in targets:
        p = os.path.join(HERE, rel)
        if not os.path.isfile(p):
            errs.append(f"MISSING required release file: {rel}")
            continue
        with open(p, encoding="utf-8") as fh:
            txt = fh.read()
        if rel.endswith(".json"):
            json.loads(txt)
        for m in LOCAL_PATH_RE.finditer(txt):
            ctx = txt[max(0, m.start() - 20):m.end() + 20].replace("\n", " ")
            errs.append(f"{rel}: machine-local path {m.group(0)!r} in '...{ctx}...'")
    if errs:
        print("PORTABILITY CHECK FAILURES:")
        for e in errs[:25]:
            print(" ", e)
        raise SystemExit(1)
    print(f"[PASS PORTABILITY] 0 local-path or JSON syntax issues across {len(targets)} release files.")


if __name__ == "__main__":
    for fn in sorted(os.listdir(MDIR)):
        if fn.endswith(".tex"):
            check_manuscript(fn)
    check_release_portability()
    print("ALL RNAAS FORMATTING & PORTABILITY CHECKS PASSED!")
