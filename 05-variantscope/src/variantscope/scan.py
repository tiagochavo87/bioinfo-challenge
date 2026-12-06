"""One streaming pass over a VCF: filters, allele table, per-sample counters, per-group allele counts.

Memory grows with the number of variants and samples, never with their product: genotypes are decoded
in chunks of lines, summarised, and dropped. Only a thinned matrix of common SNVs is kept for the PCA.
"""
from __future__ import annotations

import gzip
import io
import math
import urllib.request
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterator

import numpy as np
import pandas as pd

from . import classify as C
from .genotypes import ABSENT, MISSING, field_values, genotype_classes, parse_block
from .io import VCFHeader, read_fasta_region, read_header, same_contig

TYPE_ALIASES = {"snv": {"SNV"}, "snp": {"SNV"}, "mnp": {"MNP"}, "indel": {"INS", "DEL", "COMPLEX"},
                "ins": {"INS"}, "del": {"DEL"}, "complex": {"COMPLEX"}, "sv": {"SV"}, "other": {"SV"}}


def parse_types(text: str | None) -> set[str] | None:
    if not text:
        return None
    out: set[str] = set()
    for t in text.split(","):
        t = t.strip().lower()
        if not t:
            continue
        if t not in TYPE_ALIASES:
            raise ValueError(f"unknown variant type {t!r}; use {', '.join(sorted(TYPE_ALIASES))}")
        out |= TYPE_ALIASES[t]
    return out


@dataclass
class Filters:
    region: tuple[str, int, int] | None = None
    pass_only: bool = False
    min_qual: float | None = None
    types: set[str] | None = None
    biallelic_only: bool = False
    max_missing: float | None = None
    min_af: float | None = None
    max_af: float | None = None
    keep_monomorphic: bool = False

    def describe(self) -> dict:
        d = {k: v for k, v in self.__dict__.items() if v not in (None, False)}
        if self.region:
            d["region"] = f"{self.region[0]}:{self.region[1]}-{self.region[2]}"
        if self.types:
            d["types"] = sorted(self.types)
        return d


@dataclass
class ScanResult:
    header: VCFHeader
    source: str
    samples: list[str]
    sample_groups: list[str]
    groups: list[str]
    group_by: str
    alleles: pd.DataFrame
    sites: pd.DataFrame
    sample_stats: pd.DataFrame
    funnel: dict[str, int]
    filter_counts: Counter
    pca_matrix: np.ndarray | None
    has_genotypes: bool
    reference_used: bool = False
    info_counts: bool = False
    vaf_samples: list[str] = field(default_factory=list)


# ----------------------------------------------------------------------------------------------- record sources


def _is_url(p: str) -> bool:
    return p.startswith(("http://", "https://", "ftp://"))


def open_records(path: str, region: tuple[str, int, int] | None) -> tuple[VCFHeader, Iterator[str], bool]:
    """Header + raw data lines. Uses the tabix index (local or remote) to jump to a region when one exists."""
    from . import remote
    idx_path = path + ".tbi"
    has_index = (_is_url(path) and region is not None) or (Path(idx_path).exists() if not _is_url(path) else False)
    if region is not None and has_index:
        try:
            idx = remote.TabixIndex.parse(remote.read_all(idx_path))
        except (OSError, ValueError):
            idx = None
        if idx is not None:
            src = remote.source_for(path)
            text = remote.read_remote_header(src)
            h = read_header(io.StringIO(text))

            def lines() -> Iterator[str]:
                chrom, start, end = region
                for vbeg, vend in idx.chunks(chrom, start - 1, end):
                    yield from remote._read_virtual(src, vbeg, vend).decode("utf-8").split("\n")
            return h, lines(), True
    if _is_url(path):
        req = urllib.request.Request(path, headers={"User-Agent": remote.USER_AGENT})
        raw = urllib.request.urlopen(req, timeout=120)
        fh = io.TextIOWrapper(gzip.GzipFile(fileobj=raw) if path.endswith((".gz", ".bgz")) else raw,
                              encoding="utf-8", newline="")
    else:
        from .io import open_text
        fh = open_text(path)
    h = read_header(fh)
    return h, fh, False


# ----------------------------------------------------------------------------------------------- the scan


class _Reference:
    def __init__(self, path: str | None):
        self.path, self.chrom, self.offset, self.seq = path, None, 0, ""

    def window(self, chrom: str, pos: int) -> tuple[str, str, str] | None:
        """(5' base, ref base, 3' base) at 1-based pos, loading the contig on first use."""
        if not self.path:
            return None
        if self.chrom is None or not same_contig(self.chrom, chrom):
            self.offset, self.seq = read_fasta_region(self.path, chrom, 1, 2**31 - 1)
            self.chrom = chrom
        i = pos - self.offset
        if i < 1 or i + 1 >= len(self.seq):
            return None
        return self.seq[i - 1], self.seq[i], self.seq[i + 1]


def _info_dict(info: str) -> dict[str, str]:
    if info in (".", ""):
        return {}
    out = {}
    for kv in info.split(";"):
        k, _, v = kv.partition("=")
        out[k] = v if _ else "1"
    return out


def _float(s: str) -> float:
    try:
        return float(s)
    except ValueError:
        return math.nan


def scan(path: str, filters: Filters | None = None, panel: dict[str, dict[str, str]] | None = None,
         group_by: str = "superpopulation", samples: list[str] | None = None,
         groups_keep: list[str] | None = None, reference: str | None = None, chunk: int = 2000,
         pca_max_sites: int = 20000, writer: Callable[[str], None] | None = None,
         log: Callable[[str], None] = lambda s: None) -> ScanResult:
    f = filters or Filters()
    header, lines, _indexed = open_records(path, f.region)
    all_samples = header.samples

    # --- which samples, which groups
    keep = list(range(len(all_samples)))
    if samples is not None:
        wanted = set(samples)
        keep = [i for i, s in enumerate(all_samples) if s in wanted]
        if not keep:
            raise ValueError("none of the requested samples are in the VCF")
    if panel is not None:
        groups_of = [panel.get(all_samples[i], {}).get(group_by, "") or "unassigned" for i in keep]
        if groups_keep:
            gk = set(groups_keep)
            sel = [j for j, i in enumerate(keep)
                   if groups_of[j] in gk or panel.get(all_samples[i], {}).get("population") in gk
                   or panel.get(all_samples[i], {}).get("superpopulation") in gk]
            keep, groups_of = [keep[j] for j in sel], [groups_of[j] for j in sel]
            if not keep:
                raise ValueError(f"no sample of {sorted(gk)} in the VCF")
    else:
        groups_of = ["ALL"] * len(keep)
    kept_samples = [all_samples[i] for i in keep]
    subset = len(keep) != len(all_samples)
    keep_idx = np.asarray(keep, dtype=np.int64)
    groups = sorted(set(groups_of), key=lambda g: (g == "unassigned", g))
    gidx = np.array([groups.index(g) for g in groups_of], dtype=np.int64)
    n, G = len(kept_samples), len(groups)
    M = np.zeros((n, G), dtype=np.float32)
    if n:
        M[np.arange(n), gidx] = 1.0
    has_gt = "GT" in header.format and n > 0
    vaf_on = has_gt and n <= 20 and "AD" in header.format
    group_af_tags = {g: f"{g}_AF" for g in groups if f"{g}_AF" in header.info}
    # sites-only VCF (gnomAD / 1000 Genomes 30x annotated style): allele counts from INFO AC/AN and AC_<G>/AN_<G>
    info_mode = not has_gt and "AC" in header.info and "AN" in header.info and panel is None and samples is None
    if info_mode:
        tagged = sorted(g[3:] for g in header.info if g.startswith("AC_") and f"AN_{g[3:]}" in header.info
                        and "_" not in g[3:])
        groups = tagged or ["ALL"]
        groups_of = []
        G = len(groups)

    if writer is not None:
        writer(header.text(kept_samples if subset else None,
                           [f"##variantscope_filter=<{_fmt_filters(f)}>"]))

    # --- accumulators
    funnel = Counter()
    filter_counts: Counter = Counter()
    rows: list[dict] = []
    site_rows: list[dict] = []
    S = {k: np.zeros(n, dtype=np.int64) for k in
         ("hom_ref", "het", "hom_alt", "missing", "snv_ts", "snv_tv", "indel", "singleton", "nonref_sites")}
    F = {k: np.zeros(n, dtype=np.float64) for k in ("obs_hom", "exp_hom", "f_sites")}
    pca_rows: list[np.ndarray] = []
    pca_stride = 1
    pca_seen = 0
    ref = _Reference(reference)
    pending: list[list[str]] = []
    site_counter = 0

    def flush():
        nonlocal site_counter, pca_stride, pca_seen
        if not pending:
            return
        m = len(pending)
        if has_gt:
            a1, a2 = parse_block([p[9] for p in pending], [p[8] for p in pending], len(all_samples))
            if subset:
                a1, a2 = a1[:, keep_idx], a2[:, keep_idx]
            cls = genotype_classes(a1, a2)
            called_alleles = (a1 >= 0).astype(np.float32) + (a2 >= 0).astype(np.float32)
            called_alleles[cls["missing"]] = 0
            AN_g = called_alleles @ M                                   # m x G
            AN = AN_g.sum(axis=1)
            miss_frac = cls["missing"].mean(axis=1) if n else np.zeros(m)
        kmax = max(len(p[4].split(",")) for p in pending)
        AC_g = np.zeros((m, kmax + 1, G), dtype=np.float32)
        if info_mode:
            AN_g = np.zeros((m, G), dtype=np.float32)
            for i, p in enumerate(pending):
                inf = _info_dict(p[7])
                if groups == ["ALL"]:
                    AN_g[i, 0] = _float(inf.get("AN", "nan"))
                    for k, v in enumerate(inf.get("AC", "").split(","), start=1):
                        if k <= kmax:
                            AC_g[i, k, 0] = _float(v)
                else:
                    for g_i, g in enumerate(groups):
                        AN_g[i, g_i] = _float(inf.get(f"AN_{g}", "nan"))
                        for k, v in enumerate(inf.get(f"AC_{g}", "").split(","), start=1):
                            if k <= kmax:
                                AC_g[i, k, g_i] = _float(v)
            AN_g = np.nan_to_num(AN_g)
            AC_g = np.nan_to_num(AC_g)
            AN = AN_g.sum(axis=1)
            if groups != ["ALL"]:      # the per-group tags may not cover every sample: use the global AN/AC
                for i, p in enumerate(pending):
                    inf = _info_dict(p[7])
                    an = _float(inf.get("AN", "nan"))
                    if not math.isnan(an):
                        AN[i] = an
            miss_frac = np.zeros(m)
        if has_gt:
            for k in range(1, kmax + 1):
                hits = (a1 == k).astype(np.float32) + (a2 == k).astype(np.float32)
                AC_g[:, k, :] = hits @ M
        AC = AC_g.sum(axis=2)
        if info_mode and groups != ["ALL"]:
            for i, p in enumerate(pending):
                for k, v in enumerate(_info_dict(p[7]).get("AC", "").split(","), start=1):
                    if k <= kmax and not math.isnan(_float(v)):
                        AC[i, k] = _float(v)
        cnt = has_gt or info_mode

        keep_line = np.ones(m, dtype=bool)
        allele_keep: list[list[int]] = []
        allele_info: list[list[tuple]] = []
        for i, p in enumerate(pending):
            alts = p[4].split(",")
            infos = []
            ok_alleles = []
            for k, alt in enumerate(alts, start=1):
                t = C.allele_type(p[3], alt)
                infos.append((alt, t))
                if f.types is not None and t not in f.types:
                    continue
                if cnt and not f.keep_monomorphic and AC[i, k] == 0:
                    continue
                if cnt and (f.min_af is not None or f.max_af is not None):
                    af = AC[i, k] / AN[i] if AN[i] > 0 else math.nan
                    if math.isnan(af) or (f.min_af is not None and af < f.min_af) or \
                            (f.max_af is not None and af > f.max_af):
                        continue
                ok_alleles.append(k)
            reason = None
            if has_gt and f.max_missing is not None and miss_frac[i] > f.max_missing:
                reason = "too many missing genotypes"
            elif not ok_alleles:
                if f.types is not None and not any(t in f.types for _, t in infos):
                    reason = "type not selected"
                elif cnt and not f.keep_monomorphic and AC[i, 1:len(alts) + 1].sum() == 0:
                    reason = "no ALT allele in the selected samples"
                else:
                    reason = "allele frequency outside range"
            if reason:
                funnel[reason] += 1
                keep_line[i] = False
            allele_keep.append(ok_alleles)
            allele_info.append(infos)

        # --- per-sample counters on kept lines
        if has_gt and keep_line.any():
            kl = keep_line
            for key in ("hom_ref", "het", "hom_alt", "missing"):
                S[key] += cls[key][kl].sum(axis=0)
            nonref = (~cls["missing"] & ~cls["hom_ref"])[kl]
            S["nonref_sites"] += nonref.sum(axis=0)
            for k in range(1, kmax + 1):
                carrier = ((a1 == k) | (a2 == k))
                w_ts = np.zeros(m, dtype=np.float32)
                w_tv = np.zeros(m, dtype=np.float32)
                w_id = np.zeros(m, dtype=np.float32)
                w_sg = np.zeros(m, dtype=np.float32)
                for i in range(m):
                    if not keep_line[i] or k not in allele_keep[i]:
                        continue
                    alt, t = allele_info[i][k - 1]
                    if t == "SNV":
                        ch = C.snv_change(pending[i][3], alt)
                        if ch:
                            (w_ts if C.is_transition(*ch) else w_tv)[i] = 1
                    elif t in C.INDEL_TYPES:
                        w_id[i] = 1
                    if AC[i, k] == 1:
                        w_sg[i] = 1
                if w_ts.any() or w_tv.any() or w_id.any() or w_sg.any():
                    cf = carrier.astype(np.float32)
                    S["snv_ts"] += (w_ts @ cf).astype(np.int64)
                    S["snv_tv"] += (w_tv @ cf).astype(np.int64)
                    S["indel"] += (w_id @ cf).astype(np.int64)
                    S["singleton"] += (w_sg @ cf).astype(np.int64)
            # inbreeding coefficient on biallelic SNVs, expectation from each sample's own group
            bi = np.array([keep_line[i] and len(allele_info[i]) == 1 and allele_info[i][0][1] == "SNV"
                           for i in range(m)])
            if bi.any():
                with np.errstate(divide="ignore", invalid="ignore"):
                    p_g = np.where(AN_g[bi] > 0, AC_g[bi, 1, :] / AN_g[bi], np.nan)
                    corr = np.where(AN_g[bi] > 1, AN_g[bi] / (AN_g[bi] - 1), np.nan)
                    e_g = 1 - 2 * p_g * (1 - p_g) * corr                     # sites x G
                e_s = e_g[:, gidx]                                            # sites x n
                called = ~cls["missing"][bi] & np.isfinite(e_s) & (a2[bi] != ABSENT)
                hom = (cls["hom_ref"][bi] | cls["hom_alt"][bi]) & called
                F["obs_hom"] += hom.sum(axis=0)
                F["exp_hom"] += np.where(called, e_s, 0).sum(axis=0)
                F["f_sites"] += called.sum(axis=0)
                # common SNVs for the PCA
                gaf = AC[bi, 1] / np.where(AN[bi] > 0, AN[bi], np.nan)
                common = (gaf >= 0.05) & (gaf <= 0.95)
                if common.any():
                    d = ((a1[bi] == 1).astype(np.int8) + (a2[bi] == 1).astype(np.int8))
                    d[cls["missing"][bi]] = -1
                    for row in d[common]:
                        pca_seen += 1
                        if pca_seen % pca_stride == 0:
                            pca_rows.append(row.copy())
                    if len(pca_rows) >= 2 * pca_max_sites:
                        del pca_rows[1::2]
                        pca_stride *= 2

        # --- allele rows
        for i, p in enumerate(pending):
            if not keep_line[i]:
                continue
            if writer is not None:
                if subset:
                    st = p[9].split("\t")
                    writer("\t".join(p[:9] + [st[j] for j in keep]) + "\n")
                else:
                    writer("\t".join(p if header.samples else p[:8]) + "\n")
            info = _info_dict(p[7])
            alts = allele_info[i]
            qual = _float(p[5])
            n_types = {t for _, t in alts if t != "STAR"}
            site_rows.append({"site": site_counter, "chrom": p[0], "pos": int(p[1]), "ref": p[3],
                              "n_alt": len(alts), "qual": qual, "filter": p[6],
                              "missing_frac": float(miss_frac[i]) if has_gt else math.nan,
                              "AN": float(AN[i]) if cnt else math.nan,
                              "site_type": ("multiallelic" if len(alts) > 1 else alts[0][1]) if alts else "NA",
                              "mixed": len(n_types) > 1})
            vafs = None
            if vaf_on:
                ad = field_values(p[9], p[8], "AD")
                if ad is not None:
                    ad = [s.split(",") for s in ad]
                    vafs = ad
            info_af = info.get("AF", "").split(",")
            for k in allele_keep[i]:
                alt, t = alts[k - 1]
                r = {"site": site_counter, "chrom": p[0], "pos": int(p[1]), "id": p[2], "ref": p[3],
                     "alt": alt, "allele": k, "type": t, "qual": qual, "filter": p[6],
                     "multiallelic": len(alts) > 1, "indel_len": C.indel_length(p[3], alt)
                     if t in C.INDEL_TYPES else 0}
                ch = C.snv_change(p[3], alt) if t == "SNV" else None
                r["tstv"] = ("ts" if C.is_transition(*ch) else "tv") if ch else ""
                r["spectrum"] = C.spectrum_class(*ch) if ch else ""
                r["context"] = ""
                if ch and ref.path:
                    _, _, off = C.trim(p[3], alt)
                    w = ref.window(p[0], int(p[1]) + off)
                    if w and w[1] == ch[0]:
                        r["context"] = C.context_class(w[0], ch[0], ch[1], w[2]) or ""
                    elif w:
                        r["context"] = "REF_MISMATCH"
                if cnt:
                    r["AC"] = float(AC[i, k])
                    r["AN"] = float(AN[i])
                    r["AF"] = r["AC"] / r["AN"] if r["AN"] else math.nan
                    for g_i, g in enumerate(groups):
                        an = float(AN_g[i, g_i])
                        r[f"AC_{g}"] = float(AC_g[i, k, g_i])
                        r[f"AN_{g}"] = an
                        r[f"AF_{g}"] = r[f"AC_{g}"] / an if an else math.nan
                if len(info_af) >= k and info_af[k - 1] not in ("", "."):
                    r["info_AF"] = _float(info_af[k - 1])
                for g, tag in group_af_tags.items():
                    v = info.get(tag, "").split(",")
                    if len(v) >= k:
                        r[f"info_{tag}"] = _float(v[k - 1])
                if vafs is not None:
                    for s_i, s in enumerate(kept_samples):
                        ad = vafs[keep[s_i]]
                        try:
                            vals = [int(x) for x in ad]
                            tot = sum(vals)
                            r[f"VAF:{s}"] = vals[k] / tot if tot and k < len(vals) else math.nan
                            r[f"DP:{s}"] = tot
                        except ValueError:
                            r[f"VAF:{s}"] = math.nan
                            r[f"DP:{s}"] = math.nan
                rows.append(r)
            site_counter += 1
        funnel["kept"] += int(keep_line.sum())
        pending.clear()

    region = f.region
    n_lines = 0
    for line in lines:
        if not line or line[0] == "#":
            continue
        p = line.rstrip("\r\n").split("\t", 9)
        if len(p) < 8:
            raise ValueError(f"malformed VCF line (fewer than 8 columns): {line[:80]!r}")
        if region is not None:
            pos = int(p[1])
            if not same_contig(p[0], region[0]) or pos < region[1] or pos > region[2]:
                continue
        n_lines += 1
        funnel["records read"] += 1
        while len(p) < 10:
            p.append("")
        for flt in p[6].split(";"):
            filter_counts[flt] += 1
        if p[4] in (".", ""):
            funnel["no ALT allele"] += 1
            continue
        if f.pass_only and p[6] not in ("PASS", "."):
            funnel["FILTER not PASS"] += 1
            continue
        if f.min_qual is not None:
            q = _float(p[5])
            if math.isnan(q) or q < f.min_qual:
                funnel["QUAL below threshold"] += 1
                continue
        if f.biallelic_only and "," in p[4]:
            funnel["multiallelic"] += 1
            continue
        pending.append(p)
        if len(pending) >= chunk:
            flush()
            log(f"  {n_lines:,} records …")
    flush()
    if hasattr(lines, "close"):
        lines.close()

    alleles = pd.DataFrame(rows)
    sites = pd.DataFrame(site_rows)
    ss = pd.DataFrame({"sample": kept_samples, "group": groups_of})
    if has_gt:
        for k, v in S.items():
            ss[k] = v
        called = ss["hom_ref"] + ss["het"] + ss["hom_alt"]
        ss["called"] = called
        ss["missing_rate"] = ss["missing"] / (called + ss["missing"]).replace(0, np.nan)
        ss["het_hom_ratio"] = ss["het"] / ss["hom_alt"].replace(0, np.nan)
        ss["ts_tv"] = ss["snv_ts"] / ss["snv_tv"].replace(0, np.nan)
        denom = F["f_sites"] - F["exp_hom"]
        with np.errstate(divide="ignore", invalid="ignore"):
            ss["F_inbreeding"] = np.where(denom > 0, (F["obs_hom"] - F["exp_hom"]) / denom, np.nan)
    pca = np.vstack(pca_rows) if len(pca_rows) >= 3 else None
    order = ["records read", "outside region", "no ALT allele", "FILTER not PASS", "QUAL below threshold",
             "multiallelic", "type not selected", "too many missing genotypes",
             "no ALT allele in the selected samples", "allele frequency outside range", "kept"]
    funnel_out = {k: int(funnel.get(k, 0)) for k in order if k in funnel or k in ("records read", "kept")}
    return ScanResult(header=header, source=str(path), samples=kept_samples, sample_groups=groups_of,
                      groups=groups, group_by=group_by if panel is not None else
                      ("INFO AC_/AN_ tags" if info_mode and groups != ["ALL"] else "none"), alleles=alleles,
                      sites=sites, sample_stats=ss, funnel=funnel_out, filter_counts=filter_counts,
                      pca_matrix=pca, has_genotypes=has_gt, reference_used=bool(reference),
                      vaf_samples=kept_samples if vaf_on else [], info_counts=info_mode)


def _fmt_filters(f: Filters) -> str:
    return ",".join(f"{k}={v}" for k, v in f.describe().items()) or "none"
