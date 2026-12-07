"""The four commands: extract, cpg, scan and analyze. Each writes tables, figures and a report."""
from __future__ import annotations

import platform
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import architecture as A
from . import plots as P
from .annotation import MAIN_CHROMS, extract_promoters, one_tss_per_gene, read_tss
from .composition import positional_profile, promoter_class, seq_stats, window_profile
from .cpg import CRITERIA, Rules, find_islands, island_table
from .motifs import Motif, read_motifs, select
from .report import Report
from .scanner import Bank, scan
from .seqio import Record, encode, iter_fasta_any, mask_lowercase, parse_tss_offset, read_sequences, sha256, write_fasta, write_tsv
from .shuffle import dinuc_shuffle

HIGHLIGHT = "TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143"
GENES = "GAPDH,ACTB,TP53,MYC,INS,HBB"


def _versions() -> dict:
    import Bio
    import matplotlib
    import scipy
    return {"promoterscan": __version__, "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "pandas": pd.__version__, "matplotlib": matplotlib.__version__,
            "biopython": Bio.__version__}


def _meta(inputs: dict, params: dict, command: str) -> dict:
    return {"command": command, "inputs": {k: {"path": str(v), "sha256": sha256(v)} for k, v in inputs.items() if v},
            "parameters": params, "versions": _versions(), "date": time.strftime("%Y-%m-%d %H:%M:%S")}


def _first_tf(motifs: list[Motif], name: str) -> Motif | None:
    """The motif for a TF name: exact name first, then the first heterodimer containing it."""
    for m in motifs:
        if m.name.upper() == name.upper():
            return m
    for m in motifs:
        if name.upper() in m.name.upper().split("::"):
            return m
    return None


# =========================================================================================== extract

def run_extract(annotation: str, genome: str, out: str, upstream: int = 500, downstream: int = 100,
                all_transcripts: bool = False, noncoding: bool = False, prefix: str | None = None,
                all_chroms: bool = False, uppercase: bool = False, log=print) -> dict:
    t = read_tss(annotation)
    log(f"{len(t):,} transcripts in {annotation}")
    if all_transcripts:
        sel = t.drop_duplicates(["chrom", "strand", "tss"]).reset_index(drop=True)
        if not noncoding:
            sel = sel[sel.coding].reset_index(drop=True)
    else:
        sel = one_tss_per_gene(t, coding_only=not noncoding, chroms=None if all_chroms else MAIN_CHROMS,
                               prefix=prefix)
    log(f"{len(sel):,} TSSs kept; cutting -{upstream}..+{downstream} bp around each")
    recs = extract_promoters(sel, genome, upstream, downstream, log=log, keep_case=not uppercase)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(recs, out)
    tss_path = out.with_name(out.name.split(".")[0] + ".tss.tsv.gz")
    write_tsv(sel, tss_path)
    nfrac = np.mean([r.seq.count("N") / len(r.seq) for r in recs]) if recs else 0
    log(f"wrote {len(recs):,} promoters to {out} and the TSS table to {tss_path}")
    return {"promoters": len(recs), "tss_table": str(tss_path), "fasta": str(out), "mean_N": nfrac}


# =========================================================================================== cpg

@dataclass
class CpgOptions:
    criteria: str = "tj"
    min_len: int | None = None
    gc: float | None = None
    oe: float | None = None
    gap: int | None = None
    mask_lower: bool = False
    tss: str | None = None
    flank: int = 500
    plots: bool = True
    name: str | None = None
    seed: int = 1
    command: str = ""
    log: object = print


def run_cpg(path: str, outdir: str, o: CpgOptions) -> dict:
    out = Path(outdir)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    rules = Rules.named(o.criteria, min_len=o.min_len, gc=o.gc, oe=o.oe, gap=o.gap)
    label = CRITERIA[o.criteria]["label"]
    if any(v is not None for v in (o.min_len, o.gc, o.oe, o.gap)):
        label = (f"custom (from {o.criteria}): >= {rules.min_len} bp, GC {'>' if rules.strict else '>='} "
                 f"{100 * rules.gc:.0f} %, o/e {'>' if rules.strict else '>='} {rules.oe}, gap {rules.gap}")
    t0 = time.time()
    frames, per, profiles = [], [], []
    seq_lengths = {}
    for rec in iter_fasta_any(path):
        codes = encode(rec.seq, o.mask_lower)
        tab = island_table([Record(rec.id, rec.seq)], rules, mask_lower=o.mask_lower)
        frames.append(tab)
        n = len(codes)
        seq_lengths[rec.id] = n
        valid = int((codes < 4).sum())
        cnt = np.bincount(encode(rec.seq), minlength=5)
        acgt = int(cnt[:4].sum())
        gc_all = (cnt[1] + cnt[2]) / acgt if acgt else np.nan
        per.append({"seq": rec.id, "length": n, "unmasked_bp": valid, "gc": gc_all,
                    "islands": len(tab), "island_bp": int(tab.length.sum()),
                    "pct_in_islands": 100 * tab.length.sum() / n if n else 0,
                    "per_mb": len(tab) / max(valid, 1) * 1e6})
        if n <= 200_000 and len(profiles) < 12:
            w = min(200, max(20, n // 20))
            gc, oe, _ = window_profile(codes, w)
            x = np.arange(len(gc)) + w / 2
            profiles.append({"name": rec.id, "tss": 0, "length": n, "x": x, "gc": gc, "oe": oe,
                             "islands": list(zip(tab.start, tab.end)), "sites": [],
                             "note": f"{len(tab)} island(s)"})
        del codes
        rec = Record(rec.id, "")
        o.log(f"  {rec.id}: {n:,} bp, {len(tab):,} islands")
    isl = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    per = pd.DataFrame(per)
    write_tsv(isl, out / "cpg_islands.tsv")
    bed = isl[["seq", "start", "end", "name"]].assign(score=(isl.cpg_oe * 1000).round().astype(int).clip(upper=1000),
                                                       strand=".") if len(isl) else pd.DataFrame()
    with open(out / "cpg_islands.bed", "w", encoding="utf-8", newline="\n") as fh:
        for r in bed.itertuples(index=False):
            fh.write("\t".join(map(str, r)) + "\n")
    write_tsv(per, out / "sequences.tsv")
    o.log(f"{len(isl):,} islands in {time.time() - t0:.0f} s")

    data = {"criteria": label, "sequences": len(per), "total_bp": int(per.length.sum()) if len(per) else 0,
            "islands": int(len(isl)), "island_bp": int(isl.length.sum()) if len(isl) else 0,
            "median_length": float(isl.length.median()) if len(isl) else None,
            "mask_lower": o.mask_lower}
    tss_tab = None
    if o.tss:
        tss_tab = _tss_overlap(o.tss, isl, seq_lengths, o.flank, o.seed)
        data["tss_overlap"] = tss_tab.to_dict("records")

    name = o.name or Path(path).name
    rep = Report(f"PromoterScan · CpG islands · {name}",
                 f"criteria: {label}" + (" · soft-masked repeats excluded" if o.mask_lower else ""))
    rep.tiles = [(f"{data['sequences']:,}", "sequences"), (f"{data['total_bp'] / 1e6:,.2f} Mb", "scanned"),
                 (f"{data['islands']:,}", "CpG islands"),
                 (f"{data['median_length'] or 0:,.0f} bp", "median island length"),
                 (f"{100 * data['island_bp'] / max(data['total_bp'], 1):.2f} %", "of sequence in islands")]
    if tss_tab is not None and len(tss_tab):
        rep.tiles.append((f"{tss_tab.pct.iloc[0]:.1f} %", "of gene TSSs at an island"))
    figs = {}
    if o.plots and len(isl):
        figs["summary"] = P.island_summary(isl, out / "plots" / "islands.png", label=o.criteria.upper())
        if len(per) > 1:
            figs["density"] = P.islands_by_sequence(per.sort_values("per_mb", ascending=False).head(40),
                                                    out / "plots" / "density.png")
        if tss_tab is not None and len(tss_tab):
            figs["tss"] = P.tss_overlap_bar(tss_tab, out / "plots" / "tss_overlap.png")
        longest = per.sort_values("length").iloc[-1]
        if longest.length > 2_000_000:
            tss_pos = None
            if o.tss:
                tt = one_tss_per_gene(read_tss(o.tss), chroms=[longest.seq])
                tss_pos = tt.tss.to_numpy()
            figs["track"] = P.chromosome_track(int(longest.length), isl[isl.seq == longest.seq], tss_pos,
                                               out / "plots" / f"track_{longest.seq}.png", longest.seq)
        if profiles:
            figs["profiles"] = P.gene_tracks(profiles, out / "plots" / "profiles.png", {})
    rep.h2("Islands found")
    rep.text("A CpG island is a stretch of DNA where the dinucleotide CpG, depleted almost everywhere else in "
             "vertebrate genomes because methylated cytosines mutate to thymine, occurs close to the frequency "
             "expected from its C and G content. Most islands are unmethylated and mark gene promoters.")
    if "summary" in figs:
        rep.figure(figs["summary"])
    if "track" in figs:
        rep.figure(figs["track"])
    if "tss" in figs:
        rep.h2("Islands and gene starts")
        rep.text(f"A TSS counts as covered when an island lies within {o.flank} bp of it. The random control "
                 "draws the same number of positions uniformly from the scanned, non-N sequence.")
        rep.figure(figs["tss"])
        rep.table(tss_tab)
    if "density" in figs:
        rep.h2("Per sequence")
        rep.figure(figs["density"])
    if "profiles" in figs:
        rep.h2("CpG o/e along each sequence")
        rep.figure(figs["profiles"])
    rep.table(per)
    rep.h2("Longest islands")
    rep.table(isl.nlargest(30, "length") if len(isl) else isl)
    rep.note("Full list: cpg_islands.tsv and cpg_islands.bed (0-based, half-open; loads in IGV or the UCSC browser).")
    rep.meta = _meta({"sequences": path if Path(path).is_file() else None, "tss": o.tss}, {"criteria": o.criteria, "rules": rules.__dict__,
                                                          "mask_lower": o.mask_lower, "flank": o.flank}, o.command)
    rep.write(out, "promoterscan_cpg", data)
    return data


def _tss_overlap(annotation, isl, seq_lengths, flank, seed) -> pd.DataFrame:
    tss = one_tss_per_gene(read_tss(annotation), chroms=list(seq_lengths))
    rng = np.random.default_rng(seed)
    rows = []
    covered = {s: sorted(zip(g.start - flank, g.end + flank)) for s, g in isl.groupby("seq")} if len(isl) else {}

    def hit(chrom, pos):
        iv = covered.get(chrom, [])
        if not iv:
            return np.zeros(len(pos), bool)
        st = np.array([a for a, _ in iv])
        en = np.maximum.accumulate(np.array([b for _, b in iv]))
        i = np.searchsorted(st, pos, side="right") - 1
        return (i >= 0) & (pos < en[np.maximum(i, 0)])

    n_hit = n_tot = r_hit = 0
    for chrom, g in tss.groupby("chrom"):
        pos = g.tss.to_numpy()
        n_hit += int(hit(chrom, pos).sum())
        n_tot += len(pos)
        rnd = rng.integers(0, seq_lengths[chrom], size=len(pos))
        r_hit += int(hit(chrom, rnd).sum())
    if n_tot:
        rows.append({"label": "protein-coding gene TSSs", "n": n_tot, "covered": n_hit, "pct": 100 * n_hit / n_tot})
        rows.append({"label": "random positions", "n": n_tot, "covered": r_hit, "pct": 100 * r_hit / n_tot})
    return pd.DataFrame(rows)


# =========================================================================================== scan

@dataclass
class ScanOptions:
    tf: str | None = None
    pvalue: float = 1e-4
    pseudo: float = 0.8
    uniform: bool = False
    mask_lower: bool = False
    jobs: int = 1
    max_seqs_plot: int = 30
    plots: bool = True
    name: str | None = None
    command: str = ""
    log: object = print


def run_scan(path: str, motif_path: str, outdir: str, o: ScanOptions) -> dict:
    out = Path(outdir)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    recs = read_sequences(path)
    motifs = select(read_motifs(motif_path), o.tf)
    o.log(f"{len(recs):,} sequences, {len(motifs):,} motifs")
    bank = Bank.build([mask_lowercase(r.seq) if o.mask_lower else r.seq for r in recs], [r.id for r in recs])
    bg = np.full(4, 0.25) if o.uniform else None
    t0 = time.time()
    hits, mt = scan(bank, motifs, o.pvalue, bg=bg, pseudo=o.pseudo, jobs=o.jobs)
    o.log(f"{len(hits):,} sites in {time.time() - t0:.0f} s")
    L = dict(zip(mt.motif, mt.length))
    tf = dict(zip(mt.motif, mt.tf))
    sites = pd.DataFrame({"seq": [recs[i].id for i in hits.seq_idx], "motif": hits.motif.astype(str),
                          "tf": hits.motif.astype(str).map(tf), "start": hits.start + 1,
                          "end": hits.start + hits.motif.astype(str).map(L), "strand": hits.strand,
                          "score": hits.score.round(3), "pvalue": hits.pvalue})
    seqs = [r.seq for r in recs]
    from .annotation import revcomp
    sites["site"] = [seqs[i][s:s + L[m]] if st == "+" else revcomp(seqs[i][s:s + L[m]])
                     for i, s, m, st in zip(hits.seq_idx, hits.start, hits.motif.astype(str), hits.strand)]
    sites = sites.sort_values(["seq", "start", "pvalue"], kind="stable").reset_index(drop=True)
    write_tsv(sites, out / "sites.tsv")
    counts = A.per_motif_counts(hits, mt.motif, len(recs)).merge(mt, on="motif")
    counts["expected_by_chance"] = [
        o.pvalue * 2 * sum(max(0, n - L[m] + 1) for n in bank.lengths) for m in counts.motif]
    counts = counts[["motif", "tf", "consensus", "length", "threshold", "sites", "expected_by_chance", "seqs"]]
    counts = counts.sort_values("sites", ascending=False).reset_index(drop=True)
    write_tsv(counts, out / "motifs.tsv")
    per_seq = sites.groupby("seq").agg(sites=("motif", "size"), motifs=("motif", "nunique"),
                                       best_p=("pvalue", "min")).reindex([r.id for r in recs]).fillna(0)
    per_seq = per_seq.rename_axis("seq").reset_index()
    per_seq.insert(1, "length", [len(r.seq) for r in recs])
    write_tsv(per_seq, out / "sequences.tsv")

    data = {"sequences": len(recs), "motifs": len(motifs), "sites": int(len(sites)), "pvalue": o.pvalue,
            "background": "uniform" if o.uniform else "input composition",
            "top_motifs": counts.head(20).to_dict("records")}
    name = o.name or Path(path).name
    rep = Report(f"PromoterScan · motif scan · {name}",
                 f"{len(motifs)} motif(s) from {Path(motif_path).name} · p < {o.pvalue:g} per position and strand")
    rep.tiles = [(f"{len(recs):,}", "sequences"), (f"{int(bank.lengths.sum()):,}", "bases"),
                 (f"{len(motifs):,}", "motifs"), (f"{len(sites):,}", "sites"),
                 (f"{int((per_seq.sites > 0).sum()):,}", "sequences with a site")]
    if o.plots and len(sites):
        top = counts[counts.sites > 0].head(8).motif.tolist() if len(motifs) > 8 else list(mt.motif)
        colors = {tf[m]: P.MOTIF_COLORS[i % len(P.MOTIF_COLORS)] for i, m in enumerate(top)}
        items = []
        for r in recs[:o.max_seqs_plot]:
            s = sites[(sites.seq == r.id) & sites.motif.isin(top)]
            items.append({"name": r.id, "length": len(r.seq), "tss": parse_tss_offset(r.description),
                          "sites": list(zip(s.start - 1, s.end, s.strand, s.tf))})
        rep.h2("Where the sites are")
        rep.figure(P.site_map(items, out / "plots" / "site_map.png", colors))
        if len(recs) > o.max_seqs_plot:
            rep.note(f"First {o.max_seqs_plot} sequences shown; all sites are in sites.tsv.")
        rep.figure(P.logos([m for m in motifs if m.id in top][:12], out / "plots" / "logos.png"))
        if len(motifs) > 1:
            rep.figure(P.hits_per_motif(counts, out / "plots" / "sites_per_motif.png"))
    rep.h2("Motifs")
    rep.text("`expected_by_chance` is p x positions x 2 strands: the number of sites a random sequence of the "
             "same length and composition would give. Many more sites than that means the motif is over-represented.")
    rep.table(counts)
    rep.h2("Best sites")
    rep.table(sites.nsmallest(60, "pvalue"))
    rep.meta = _meta({"sequences": path, "motifs": motif_path},
                     {"tf": o.tf, "pvalue": o.pvalue, "pseudocount": o.pseudo, "uniform": o.uniform,
                      "mask_lowercase": o.mask_lower}, o.command)
    rep.write(out, "promoterscan_scan", data)
    return data


# =========================================================================================== analyze

@dataclass
class AnalyzeOptions:
    tss: int | None = None
    tf: str | None = None
    pvalue: float = 1e-4
    pseudo: float = 0.8
    jobs: int = 1
    seed: int = 1
    criteria: str = "tj"
    mask_repeats: bool = True
    highlight: str = HIGHLIGHT
    genes: str = GENES
    all_sites: bool = False
    plots: bool = True
    name: str | None = None
    command: str = ""
    log: object = print


def run_analyze(path: str, motif_path: str, outdir: str, o: AnalyzeOptions) -> dict:
    out = Path(outdir)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    log = o.log
    recs = read_sequences(path)
    # --- align on the TSS: keep the most common (length, tss) combination
    combos = Counter((len(r.seq), o.tss if o.tss is not None else parse_tss_offset(r.description)) for r in recs)
    (L, tss), _ = combos.most_common(1)[0]
    if tss is None:
        raise ValueError("TSS position unknown: use FASTA from `promoterscan extract` or pass --tss")
    kept = [r for r in recs if len(r.seq) == L and (o.tss if o.tss is not None else parse_tss_offset(r.description)) == tss]
    dropped = len(recs) - len(kept)
    recs = kept
    log(f"{len(recs):,} promoters of {L} bp, TSS at index {tss}" + (f" ({dropped} of other lengths skipped)" if dropped else ""))

    # --- composition and classes
    rows = []
    crit = o.criteria if L >= Rules.named(o.criteria).min_len else "ggf"
    rules = Rules.named(crit)
    for r in recs:
        st = seq_stats(r.seq)
        cls, best_oe, best_gc = promoter_class(r.seq)
        isl = find_islands(r.seq, rules)
        rows.append({"promoter": r.id, "gc": st["gc"], "cpg_oe": st["cpg_oe"], "cpg_per_100bp": 100 * st["cpg"] / L,
                     "cpg_class": cls, "best_window_oe": best_oe, "best_window_gc": best_gc,
                     "cpg_island": bool(isl), "island_covers_tss": any(a <= tss < b for a, b in isl),
                     "n_frac": st["n_frac"]})
    prom = pd.DataFrame(rows)
    classes = prom.cpg_class
    nclass = classes.value_counts()
    log("classes: " + ", ".join(f"{k} {v:,}" for k, v in nclass.items()))
    profiles = {}
    for c in ("HCP", "ICP", "LCP"):
        seqs = [r.seq for r, k in zip(recs, classes) if k == c]
        if len(seqs) >= 10:
            pr = positional_profile(seqs, 50, 10)
            pr["position"] = pr.centre - tss
            profiles[c] = pr

    # --- motif scanning: promoters and dinucleotide-shuffled copies
    motifs = select(read_motifs(motif_path), o.tf)
    log(f"scanning {len(motifs):,} motifs on both strands (p < {o.pvalue:g}) in promoters and shuffled copies")
    masked = any(any(c.islower() for c in r.seq[:: 7]) for r in recs[:200])
    use_mask = o.mask_repeats and masked
    scan_seqs = [mask_lowercase(r.seq) for r in recs] if use_mask else [r.seq.upper() for r in recs]
    if use_mask:
        rep_frac = float(np.mean([s.count("N") for s in scan_seqs])) / L
        log(f"  soft-masked repeats ({100 * rep_frac:.1f} % of bases) are excluded from motif scanning")
    rng = np.random.default_rng(o.seed)
    shuffled = [dinuc_shuffle(s, rng) for s in scan_seqs]
    bank = Bank.build(scan_seqs, [r.id for r in recs])
    bg_bank = Bank.build(shuffled, [r.id for r in recs])
    bgf = bank.composition()
    t0 = time.time()
    hits, mt = scan(bank, motifs, o.pvalue, bg=bgf, pseudo=o.pseudo, jobs=o.jobs)
    log(f"  promoters: {len(hits):,} sites ({time.time() - t0:.0f} s)")
    t0 = time.time()
    bhits, _ = scan(bg_bank, motifs, o.pvalue, bg=bgf, pseudo=o.pseudo, jobs=o.jobs)
    log(f"  shuffled:  {len(bhits):,} sites ({time.time() - t0:.0f} s)")
    hits, bhits = A.nonoverlapping(hits, mt).reset_index(drop=True), A.nonoverlapping(bhits, mt).reset_index(drop=True)
    log(f"  after merging overlapping sites: {len(hits):,} in promoters, {len(bhits):,} in shuffles")
    ann = _annotation_for(motif_path)
    enr = A.enrichment(hits, bhits, mt, len(recs), len(recs))
    pos = A.positional(hits, mt, L, tss)
    bc = A.by_class(hits, mt, classes, "HCP", "LCP")
    if ann is not None:
        for df in (enr, pos, bc):
            df.insert(2, "family", df.motif.map(ann))
    write_tsv(prom, out / "promoters.tsv.gz")
    write_tsv(enr, out / "motif_enrichment.tsv")
    write_tsv(pos, out / "motif_positions.tsv")
    write_tsv(bc, out / "motifs_by_class.tsv")

    # --- highlighted TFs
    hl = []
    for name in [x.strip() for x in (o.highlight or "").split(",") if x.strip()]:
        m = _first_tf(motifs, name)
        if m is not None and m.id not in [h.id for h in hl]:
            hl.append(m)
    tfname = dict(zip(mt.motif, mt.tf))
    sites_pos = A.site_positions(hits, mt, tss)
    site_tab = pd.DataFrame({"promoter": [recs[i].id for i in hits.seq_idx], "motif": hits.motif.astype(str),
                             "tf": hits.motif.astype(str).map(tfname), "position": sites_pos.round(1),
                             "strand": hits.strand, "score": hits.score.round(3), "pvalue": hits.pvalue})
    if o.all_sites:
        write_tsv(site_tab, out / "sites_all.tsv.gz")
    hl_ids = [m.id for m in hl]
    write_tsv(site_tab[site_tab.motif.isin(hl_ids)], out / "sites_highlighted.tsv.gz")

    tata = None
    tbp = next((m for m in hl if m.name.upper() == "TBP"), None)
    if tbp is not None:
        tata = A.window_rate(hits, mt, tbp.id, classes, tss, -40, -20)

    # --- figures
    figs = {}
    if o.plots:
        figs["bimodal"] = P.cpg_bimodality(prom, out / "plots" / "cpg_classes.png")
        if profiles:
            figs["profiles"] = P.tss_profiles(profiles, out / "plots" / "tss_profiles.png")
        figs["volcano"] = P.volcano(enr, out / "plots" / "enrichment_volcano.png")
        sig = pos[(pos.q_position < 0.05) & (pos.sites >= 50)]
        fam = sig["family"].where(sig["family"].astype(str) != "", sig.tf) if "family" in sig else sig.tf
        top_pos = sig.assign(_f=fam.fillna(sig.tf)).drop_duplicates("_f").head(30).sort_values("peak")
        if len(top_pos):
            mat = A.position_matrix(hits, mt, top_pos.motif.tolist(), L, tss, bin_size=10)
            labels = [f"{r.tf}  ({r.peak:+.0f})" for r in top_pos.itertuples()]
            figs["heatmap"] = P.positional_heatmap(
                mat, labels, out / "plots" / "positional_heatmap.png",
                "Position-specific motifs, best one per TF family, sorted by peak position")
        if hl:
            series = {}
            for m in hl:
                per = {}
                for c in ("HCP", "LCP"):
                    idx = np.flatnonzero(classes.to_numpy() == c)
                    if len(idx) < 10:
                        continue
                    sub = hits[(hits.motif.astype(str) == m.id) & hits.seq_idx.isin(idx)]
                    mat = A.position_matrix(sub, mt, [m.id], L, tss, bin_size=10)
                    s = mat.iloc[0] * 1000 / len(idx)
                    per[c] = s.rolling(3, center=True, min_periods=1).mean()
                if per:
                    series[m.name] = per
            if series:
                figs["panels"] = P.positional_panels(series, out / "plots" / "key_motifs_by_position.png")
            figs["logos"] = P.logos(hl, out / "plots" / "key_motif_logos.png")
        if (classes == "HCP").sum() and (classes == "LCP").sum():
            figs["classes"] = P.class_scatter(bc, "HCP", "LCP", out / "plots" / "hcp_vs_lcp_motifs.png")
        genes = [g.strip() for g in (o.genes or "").split(",") if g.strip()]
        items = _gene_items(recs, genes, hits, mt, hl_ids, tss, rules)
        if items:
            colors = {m.name: P.MOTIF_COLORS[i % len(P.MOTIF_COLORS)] for i, m in enumerate(hl)}
            figs["genes"] = P.gene_tracks(items, out / "plots" / "gene_promoters.png", colors)

    # --- report
    n = len(recs)
    pct = lambda k: 100 * nclass.get(k, 0) / n  # noqa: E731
    n_enr = int((enr.direction == "enriched").sum())
    n_pos = int((pos.q_position < 0.05).sum()) if len(pos) else 0
    data = {"promoters": n, "length": L, "tss_index": tss, "classes": nclass.to_dict(),
            "pct_cpg_island": 100 * prom.cpg_island.mean(), "pct_island_at_tss": 100 * prom.island_covers_tss.mean(),
            "repeats_masked": use_mask,
            "motifs": len(motifs), "sites": int(len(hits)), "sites_shuffled": int(len(bhits)),
            "enriched": n_enr, "depleted": int((enr.direction == "depleted").sum()), "positional": n_pos,
            "tata_window_pct": tata,
            "top_enriched": enr[enr.direction == "enriched"].head(25).to_dict("records"),
            "top_positional": pos.head(25).to_dict("records")}
    name = o.name or Path(path).name
    rep = Report(f"PromoterScan · promoter architecture · {name}",
                 f"{n:,} promoters, {-tss:+d} to {L - tss:+d} bp around the TSS · {len(motifs)} motifs "
                 f"from {Path(motif_path).name}")
    rep.tiles = [(f"{n:,}", "promoters"), (f"{pct('HCP'):.0f} / {pct('ICP'):.0f} / {pct('LCP'):.0f} %", "HCP / ICP / LCP"),
                 (f"{data['pct_island_at_tss']:.0f} %", "TSS inside a CpG island"),
                 (f"{len(motifs):,}", "motifs scanned"), (f"{n_enr:,}", "enriched vs shuffled"),
                 (f"{n_pos:,}", "with a preferred position")]
    if tata:
        rep.tiles.append((f"{tata.get('LCP', 0):.1f} vs {tata.get('HCP', 0):.1f} %", "TATA at -30: LCP vs HCP"))
    rep.h2("1. Two kinds of promoters")
    rep.text("Each promoter is classed by its best 500-bp window (Weber et al. 2007): HCP when some window has CpG "
             "o/e > 0.75 and GC > 55 %, LCP when no window reaches o/e 0.48, ICP in between. CpG islands are called "
             f"inside each promoter with the {CRITERIA[crit]['label']} rules.")
    for k in ("bimodal", "profiles"):
        if k in figs:
            rep.figure(figs[k])
    rep.h2("2. Motifs over-represented in promoters")
    rep.text("Every motif is scanned on both strands of the promoters and of one dinucleotide-shuffled copy of each "
             "promoter, which keeps GC content and CpG depletion but destroys real binding sites. Overlapping sites of "
             "one motif count once. Fold change compares site counts; q-values are Benjamini–Hochberg over motifs."
             + (" Repeats (soft-masked, lower-case bases) are left out of both, so a transposon family that carries a "
                "motif at a fixed distance from the TSS does not pass for a promoter element." if use_mask else ""))
    if "volcano" in figs:
        rep.figure(figs["volcano"])
    rep.table(enr[enr.direction == "enriched"].head(30)[[c for c in enr.columns if c not in ("q_promoters",)]])
    rep.note("Sorted by fold change; motifs found in fewer than 1 % of promoters are listed too.")
    rep.h2("3. Motifs with a preferred position")
    rep.text("Sites of a motif that matters for transcription initiation pile up at a fixed distance from the TSS. "
             "For each motif, windows of 20, 50 and 100 bp are slid along the promoter and the window with the most "
             "sites beyond a uniform spread is reported (binomial test, Bonferroni over windows).")
    for k in ("heatmap", "panels", "logos"):
        if k in figs:
            rep.figure(figs[k])
    rep.table(pos.head(30))
    rep.h2("4. HCP vs LCP promoters")
    if tata:
        rep.text("TATA box (TBP motif centred 20–40 bp upstream of the TSS): " +
                 ", ".join(f"{k} {v:.1f} %" for k, v in sorted(tata.items())) + " of promoters.")
    if "classes" in figs:
        rep.figure(figs["classes"])
    rep.table(bc.head(30))
    if "genes" in figs:
        rep.h2("5. Individual promoters")
        rep.text("CpG o/e along each promoter, CpG islands (dark bars) and sites of the highlighted motifs.")
        rep.figure(figs["genes"])
    rep.note("Tables: promoters.tsv.gz, motif_enrichment.tsv, motif_positions.tsv, motifs_by_class.tsv, "
             "sites_highlighted.tsv.gz" + (", sites_all.tsv.gz" if o.all_sites else "") + ".")
    rep.meta = _meta({"promoters": path, "motifs": motif_path},
                     {"tss_index": tss, "length": L, "pvalue": o.pvalue, "pseudocount": o.pseudo, "seed": o.seed,
                      "criteria": crit, "tf": o.tf, "mask_repeats": use_mask, "background": [round(float(x), 4) for x in bgf]},
                     o.command)
    rep.write(out, "promoterscan_report", data)
    return data


def _annotation_for(motif_path: str):
    p = Path(motif_path)
    cand = p.with_name(p.name.rsplit(".", 1)[0] + ".annotation.tsv")
    if cand.exists():
        a = pd.read_csv(cand, sep="\t")
        return dict(zip(a.motif, a.family.fillna("")))
    return None


def _gene_items(recs, genes, hits, mt, motif_ids, tss, rules):
    by_id = {r.id: (i, r) for i, r in enumerate(recs)}
    L = dict(zip(mt.motif, mt.length))
    tf = dict(zip(mt.motif, mt.tf))
    items = []
    sub = hits[hits.motif.astype(str).isin(motif_ids)]
    for g in genes:
        if g not in by_id:
            continue
        i, r = by_id[g]
        codes = encode(r.seq)
        w = 100
        gc, oe, _ = window_profile(codes, w)
        x = np.arange(len(gc)) + w / 2
        s = sub[sub.seq_idx == i]
        st = seq_stats(r.seq)
        cls = promoter_class(r.seq)[0]
        lower = np.frombuffer(r.seq.encode("ascii", "replace"), dtype=np.uint8) >= ord("a")
        edges = np.flatnonzero(np.diff(np.concatenate(([0], lower.astype(np.int8), [0]))))
        items.append({"name": g, "tss": tss, "length": len(r.seq), "x": x, "gc": gc, "oe": oe,
                      "repeats": list(zip(edges[::2], edges[1::2])),
                      "islands": find_islands(r.seq, rules),
                      "sites": [(a, a + L[m], st_, tf[m]) for a, m, st_ in zip(s.start, s.motif.astype(str), s.strand)],
                      "note": f"{cls} · GC {100 * st['gc']:.0f} % · CpG o/e {st['cpg_oe']:.2f}"})
    return items
