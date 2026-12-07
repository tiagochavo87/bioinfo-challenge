"""The two or three numbers that matter in each kind of report, and one sentence that says what they mean.

One function per tool (and per sub-command when the JSON differs); anything unknown falls back to the scalar
values at the top of the JSON.
"""
from __future__ import annotations

import math
import re


def _g(d, *keys, default=None):
    for k in keys:
        if not isinstance(d, dict):
            return default
        d = d.get(k)
    return default if d is None else d


def _pct(x, digits=1):
    return None if x is None else round(100 * x, digits)


def _n(x):
    return f"{x:,}" if isinstance(x, int) else str(x)


def _strip(md: str) -> str:
    return re.sub(r"\*\*([^*]+)\*\*", r"\1", md)


def genoqc(d):
    a = d.get("assembly") or {}
    seqs = d.get("sequences") or []
    gc = a.get("gc_percent") if a.get("gc_percent") is not None else (seqs[0].get("gc_percent") if seqs else None)
    status = d.get("status", "")
    bad = [s for s in seqs if s.get("status") not in ("PASS", None)]
    m = [("status", status), ("sequences", a.get("n_sequences")), ("total bp", a.get("total_length")),
         ("N50", a.get("N50")), ("GC %", round(gc, 2) if gc is not None else None)]
    text = (f"{a.get('n_sequences')} sequence(s), {_n(a.get('total_length'))} bp, GC {gc:.2f} %: QC **{status}**"
            if gc is not None else f"QC **{status}**")
    if bad:
        text += f"; {len(bad)} sequence(s) flagged ({', '.join(sorted({s['status'] for s in bad}))})"
    kind = {"PASS": "good", "WARN": "warn", "FAIL": "bad"}.get(status, "")
    return m, text, kind


def phylocompare(d):
    if "distance" in d:
        x = d["distance"]
        m = [("taxa", x.get("n_taxa")), ("RF", x.get("rf")), ("normalised RF", x.get("rf_normalized")),
             ("conflicting splits", d.get("n_conflicting"))]
        return m, (f"**{d.get('tree_a')}** vs **{d.get('tree_b')}**: RF {x.get('rf')} of {x.get('max_rf')} "
                   f"(nRF {x.get('rf_normalized', 0):.2f}); {d.get('n_conflicting')} splits conflict, "
                   f"{d.get('n_unresolved')} are only unresolved"), ""
    if "consensus_newick" in d:
        ref = d.get("reference") or {}
        m = [("trees", d.get("n_trees")), ("consensus splits", d.get("n_consensus_splits")),
             ("mean RF to consensus", d.get("mean_rf_to_consensus")),
             ("reference mean support", ref.get("mean_support"))]
        t = f"{_n(d.get('n_trees'))} trees, majority-rule consensus with {d.get('n_consensus_splits')} splits"
        if ref:
            t += (f"; {ref.get('label')} splits have mean support {ref.get('mean_support', 0):.2f} "
                  f"({ref.get('splits_below_0.5')} below 0.5)")
        return m, t, ""
    m = [("trees", d.get("n_trees")), ("mean RF", d.get("rf_mean")), ("mean nRF", d.get("nrf_mean")),
         ("medoid", d.get("medoid"))]
    bf = d.get("by_file") or []
    t = f"{d.get('n_trees')} trees, mean RF {d.get('rf_mean', 0):.1f} (range {d.get('rf_min')}–{d.get('rf_max')}), " \
        f"medoid **{d.get('medoid')}**"
    if bf:
        w = [r["mean"] for r in bf if r.get("kind") == "within"]
        b = [r["mean"] for r in bf if r.get("kind") == "between"]
        if w and b:
            t += f"; RF within runs {sum(w) / len(w):.2f} vs between runs {sum(b) / len(b):.2f}"
    return m, t, ""


def orthologfinder(d):
    s = d.get("summary") or {}
    if "groups" in s:
        g = s["groups"]
        m = [("proteomes", len(s.get("proteomes", {}))), ("groups (2+)", g.get("groups_with_2plus_members")),
             ("core", g.get("core_all_proteomes")), ("core single-copy", g.get("core_single_copy"))]
        return m, (f"{len(s.get('proteomes', {}))} proteomes: {g.get('core_all_proteomes')} ortholog groups in all, "
                   f"{g.get('core_single_copy')} single-copy, {g.get('singletons')} singletons"), ""
    v = s.get("validation") or {}
    m = [("RBH pairs", s.get("rbh_pairs")), ("median identity %", _g(s, "rbh_identity", "median")),
         ("gene-order ρ", s.get("gene_order_spearman")), ("precision", v.get("precision")),
         ("recall", v.get("recall"))]
    sp = list((s.get("proteins") or {}).keys())
    t = f"{' × '.join(sp)}: **{s.get('rbh_pairs')}** reciprocal best hits, median identity " \
        f"{_g(s, 'rbh_identity', 'median', default=float('nan')):.1f} %"
    if v.get("precision") is not None:
        t += f"; against gene names precision {v['precision']:.2f}, recall {v.get('recall', float('nan')):.2f}"
    return m, t, ""


def evorate(d):
    s = d.get("summary") or {}
    sel = s.get("selection_counts") or {}
    if "genome_a" in s:
        m = [("genes", s.get("genes_analysed")), ("median ω", s.get("median_omega")),
             ("purifying", sel.get("purifying", 0)), ("positive", sel.get("positive", 0)),
             ("concatenated ω (ML)", _g(s, "concatenated", "ml_omega"))]
        hi = (s.get("highest_omega") or [{}])[0]
        return m, (f"{s.get('genome_a')} vs {s.get('genome_b')}: median ω = {s.get('median_omega', 0):.3f} over "
                   f"{s.get('genes_analysed')} genes; {sel.get('purifying', 0)} under purifying selection, "
                   f"{sel.get('positive', 0)} positive; highest ω {hi.get('gene')} ({hi.get('omega', 0):.2f})"), ""
    mw = s.get("max_window") or {}
    m = [("sequences", s.get("sequences")), ("pairs", s.get("pairs")), ("median ω", s.get("median_omega")),
         ("pairs ω > 1", s.get("pairs_omega_gt_1")), ("positive (LRT)", sel.get("positive", 0))]
    return m, (f"{s.get('sequences')} sequences, {s.get('pairs')} pairs: median ω {s.get('median_omega', 0):.2f}, "
               f"{sel.get('positive', 0)} pairs with significant positive selection; peak window codons "
               f"{int(mw.get('start', 0))}–{int(mw.get('end', 0))} (ω {mw.get('omega', 0):.2f})"), ""


def variantscope(d):
    s = d.get("summary") or {}
    fst = d.get("fst") or []
    top = max(fst, key=lambda r: r.get("fst_hudson") or 0) if fst else None
    m = [("records", s.get("records")), ("SNV sites", s.get("snv_sites")), ("indel sites", s.get("indel_sites")),
         ("Ts/Tv", s.get("ts_tv")), ("samples", d.get("samples"))]
    t = f"{_n(s.get('records'))} records in {d.get('region')}: Ts/Tv {s.get('ts_tv', 0):.2f}"
    if top:
        m.append(("max FST", top["fst_hudson"]))
        t += f"; highest FST {top['group_1']}–{top['group_2']} = {top['fst_hudson']:.3f}"
    return m, t, ""


def genenetwork(d):
    if "comparison" in d:
        c = d["comparison"]
        labels = d.get("labels") or ["1", "2"]
        m = [("shared genes", c.get("shared_nodes")), ("edge Jaccard", c.get("edge_jaccard")),
             ("degree ρ", c.get("degree_spearman")), ("shared hubs", c.get("shared_hubs"))]
        return m, (f"{labels[0]} vs {labels[1]}: edge Jaccard {c.get('edge_jaccard', 0):.2f}, degree ρ "
                   f"{c.get('degree_spearman', 0):.2f}, {c.get('shared_hubs')} shared hubs "
                   f"({c.get('hub_overlap_expected', 0):.0f} expected)"), ""
    s = d.get("summary") or {}
    top = (d.get("top_genes") or [{}])[0]
    m = [("genes", s.get("nodes")), ("edges", s.get("edges")), ("modules", _g(d, "modules_info", "modules")),
         ("top hub", top.get("gene"))]
    t = f"{_n(s.get('nodes'))} genes, {_n(s.get('edges'))} edges, {_g(d, 'modules_info', 'modules')} modules; " \
        f"top hub **{top.get('gene')}** (degree {top.get('degree')})"
    tests = [r for r in (d.get("geneset_tests") or []) if r.get("metric") == "degree"]
    if tests:
        r = tests[0]
        m.append((f"AUC {r['gene_set']} (degree)", r.get("auc")))
        t += f"; {r['gene_set']} genes have higher degree, AUC {r['auc']:.2f}"
    return m, t, ""


def promoterscan(d):
    if "islands" in d:
        tss = (d.get("tss_overlap") or [{}])
        cov = next((r for r in tss if "TSS" in r.get("label", "")), {})
        rnd = next((r for r in tss if "random" in r.get("label", "")), {})
        m = [("islands", d.get("islands")), ("bp scanned", d.get("total_bp")), ("median length", d.get("median_length")),
             ("TSS in island %", cov.get("pct"))]
        t = f"{_n(d.get('islands'))} CpG islands ({d.get('criteria', '').split(' (')[0]})"
        if cov:
            t += f"; {cov['pct']:.1f} % of TSSs fall in one vs {rnd.get('pct', float('nan')):.1f} % of random positions"
        return m, t, ""
    if "top_motifs" in d:
        top = (d.get("top_motifs") or [{}])[0]
        m = [("sequences", d.get("sequences")), ("motifs", d.get("motifs")), ("sites", d.get("sites"))]
        return m, (f"{d.get('sites')} sites of {d.get('motifs')} motifs in {d.get('sequences')} promoters; most "
                   f"frequent {top.get('tf')} ({top.get('sites')} sites, {top.get('expected_by_chance', 0):.1f} "
                   "expected)"), ""
    te = (d.get("top_enriched") or [{}])[0]
    tp = (d.get("top_positional") or [{}])[0]
    m = [("promoters", d.get("promoters")), ("HCP", _g(d, "classes", "HCP")), ("motifs enriched", d.get("enriched")),
         ("positional motifs", d.get("positional"))]
    return m, (f"{_n(d.get('promoters'))} promoters, {d.get('pct_cpg_island', 0):.1f} % with a CpG island; "
               f"{d.get('enriched')} of {d.get('motifs')} motifs enriched over shuffles (top {te.get('tf')}, "
               f"{te.get('fold', 0):.2f}×); {d.get('positional')} positionally constrained"), ""


def proteinstability(d):
    if "proteins" in d and isinstance(d["proteins"], list):
        ps = d["proteins"]
        rows = []
        for p in ps[:4]:
            pr = p.get("properties", {})
            ii = str(pr.get("Instability index", "")).split(" ")[0]
            rows.append(f"{p.get('id')} pI {pr.get('Theoretical pI')}, GRAVY {pr.get('GRAVY')}, II {ii}")
        m = [("proteins", len(ps))]
        if len(ps) == 1:
            pr = ps[0].get("properties", {})
            for k in ("Number of amino acids", "Theoretical pI", "GRAVY", "Instability index"):
                if k in pr:
                    m.append((k.replace("Number of amino acids", "length"), str(pr[k]).split(" (")[0]))
        return m, "ProtParam set for " + "; ".join(rows), ""
    if "proteomes" in d:
        fam = d.get("family_summary") or []
        best = max(fam, key=lambda r: r.get("families_rising") or 0) if fam else {}
        tc = d.get("trait_correlations") or []
        ii = next((r for r in tc if r.get("column") == "instability"), {})
        m = [("proteomes", len(d["proteomes"])), ("families", best.get("families")),
             (f"{best.get('index')} rising", best.get("families_rising"))]
        t = (f"{len(d['proteomes'])} proteomes: {best.get('index')} rises with growth temperature in "
             f"{best.get('families_rising')} of {best.get('families')} protein families")
        if ii:
            t += f"; instability index ρ = {ii.get('spearman_rho', 0):.2f} (p = {ii.get('p', 1):.2g})"
        return m, t, ""
    if "summary" in d:
        s = d["summary"]
        m = [("proteins", s.get("proteins")), ("median pI", s.get("median_pi")),
             ("median GRAVY", s.get("median_gravy")), ("unstable (II ≥ 40) %", _pct(s.get("unstable_fraction")))]
        return m, (f"{_n(s.get('proteins'))} proteins: median pI {s.get('median_pi', 0):.2f}, "
                   f"{_pct(s.get('unstable_fraction'))} % called unstable by the instability index"), ""
    if "correlations" in d:
        cor = [r for r in d["correlations"] if r.get("column") == "instability"]
        mods = d.get("models") or []
        best = max(mods, key=lambda r: r.get("cv_r2") or -1) if mods else {}
        m = [("organisms", len({r.get("organism") for r in cor})),
             ("best CV R²", best.get("cv_r2")), ("best predictor", best.get("predictor"))]
        rho = ", ".join(f"{r['organism']} {r['spearman_rho']:.2f}" for r in cor)
        return m, (f"instability index vs melting temperature, Spearman ρ: {rho}; best model "
                   f"{best.get('predictor')} ({best.get('organism')}, CV R² {best.get('cv_r2', 0):.2f})"), ""
    return generic(d)


def biodataforge(d):
    f = d.get("findings") or []
    m = []
    if isinstance(d.get("files"), dict):
        sums = [v.get("summary", {}) for v in d["files"].values() if isinstance(v, dict)]
        errs = sum(r.get("errors", 0) for r in sums)
        warns = sum(r.get("warnings", 0) for r in sums)
        fit = d.get("contig_fit") or []
        ok = sum(r.get("verdict") == "works as is" for r in fit)
        m = [("files", len(sums)), ("errors", errs), ("warnings", warns), ("file × FASTA fits", f"{ok}/{len(fit)}")]
        return m, (f"{len(sums)} files inspected: {errs} errors, {warns} warnings; {ok} of {len(fit)} file × FASTA "
                   "pairs work as is"), "bad" if errs else ("warn" if warns else "good")
    if "concordance" in d:
        m = [("VCF × reference", len(d["concordance"]))]
    elif "fit" in d:
        m = [("FASTA tested", len(d["fit"]))]
    elif "sources" in d:
        m = [("sources", len(d["sources"]))]
    elif "columns" in d:
        m = [("columns", len(d["columns"])), ("issues", len(d.get("issues") or []))]
    m.append(("findings", len(f)))
    key = next((x for x in f if "No error is raised" in x or "because `--build`" in x), f[0] if f else "")
    return m, _strip(key).replace("`", ""), ""


def generic(d):
    m = []
    for k, v in d.items():
        if k == "meta":
            continue
        if isinstance(v, (int, float)) and not isinstance(v, bool) and not (isinstance(v, float) and math.isnan(v)):
            m.append((k, v))
        if len(m) >= 5:
            break
    return m, "", ""


ADAPTERS = {"genoqc": genoqc, "phylocompare": phylocompare, "orthologfinder": orthologfinder, "evorate": evorate,
            "variantscope": variantscope, "genenetwork": genenetwork, "promoterscan": promoterscan,
            "proteinstability": proteinstability, "biodataforge": biodataforge}


def headline(tool: str, data: dict):
    try:
        return ADAPTERS.get(tool, generic)(data)
    except (TypeError, ValueError, KeyError, AttributeError, IndexError):
        return generic(data)
