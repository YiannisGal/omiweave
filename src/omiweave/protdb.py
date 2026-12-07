"""Search databases for metaproteomics, one per sample and one pooled (D-047).

A metaproteome is identified by searching its spectra against protein sequences. For a community the usual practice
is a database built from the same samples' metagenome: the proteins predicted on their assemblies or MAGs. Ready-made
proteomes (UniProt) or the user's own FASTA files can be added or used instead. Common laboratory contaminants (cRAP)
are always added unless switched off; decoys are not added here (the search engine adds them, e.g. quantms
`--add_decoys`).

Sources (checked 2026-12-04):
- nf-core/mag: assembly proteins `Annotation/Prodigal/[assembler]-[sample/group].faa.gz`; bin proteins
  `Annotation/Prokka/[assembler]/[bin]/[assembler]-[binner]-[bin].faa` (nf-co.re/mag/output).
- UniProt: `https://rest.uniprot.org/uniprotkb/stream?query=proteome:<UP…>&format=fasta`.
- cRAP (common Repository of Adventitious Proteins, the GPM): ftp://ftp.thegpm.org/fasta/cRAP/

Outputs in `outdir`: `<sample>.fasta` per sample, `all_samples.fasta` (pooled, identical sequences once),
`protein_map.tsv` (accession → sample, source, MAG/bin, original ID, sequence MD5) and `database_summary.tsv`.
"""
from __future__ import annotations

import glob
import gzip
import hashlib
import os
import re
import subprocess
from typing import Iterator

import pandas as pd

UNIPROT = "https://rest.uniprot.org/uniprotkb/stream?query={query}&format=fasta"
CRAP_URL = "ftp://ftp.thegpm.org/fasta/cRAP/crap.fasta"
LARGE = 2_000_000          # sequences above which target-decoy FDR estimation gets weak (warning only)


def read_fasta(path: str) -> Iterator[tuple[str, str]]:
    """(header without '>', sequence) of a FASTA file, gzipped or not; '*' stop symbols removed."""
    opener = gzip.open if path.endswith(".gz") else open
    head, seq = None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip()
            if ln.startswith(">"):
                if head is not None:
                    yield head, "".join(seq).replace("*", "")
                head, seq = ln[1:].strip(), []
            elif ln:
                seq.append(ln)
    if head is not None:
        yield head, "".join(seq).replace("*", "")


def _bin_sample(rest: str, known: set[str]) -> str:
    """The sample of a bin from the part of its name after '<assembler>-<binner>-': MetaBAT2 'S1.3', MaxBin2 'S1.001',
    CONCOCT / SemiBin2 'S1_0' (ST-030 G2). With known sample names the longest matching one wins (names may contain
    '_' or '.'); otherwise the trailing bin number is removed."""
    hits = [s for s in known if rest == s or rest.startswith(s + ".") or rest.startswith(s + "_")]
    if hits:
        return max(hits, key=len)
    return re.sub(r"[._]\d+$", "", rest)


def mag_proteins(results: str, which: str = "assembly", known: set[str] | None = None) -> dict[str, list[tuple[str, str]]]:
    """{sample: [(file, tag)]} from an nf-core/mag results folder. which='assembly': Prodigal on each assembly (all
    contigs, binned or not; one file per assembler, e.g. MEGAHIT and SPAdes, both used); which='bins': Prokka on each
    bin (only binned genomes, but each protein knows its MAG). Layouts: mag 5.5 writes
    Annotation/Prodigal/<assembler>/<sample>/<assembler>-<sample>_prodigal.faa.gz (ST-028 A1, ST-030 G1); the docs show
    Annotation/Prodigal/<assembler>-<sample>.faa.gz; both are read."""
    out: dict[str, list[tuple[str, str]]] = {}
    for p in sorted(glob.glob(os.path.join(results, "**", "Annotation", "Prodigal", "**", "*.faa*"), recursive=True)):
        if which != "assembly":
            break
        rel = os.path.relpath(p, p[: p.index(os.sep + "Prodigal" + os.sep) + len("/Prodigal/")]).split(os.sep)
        stem = re.sub(r"(_prodigal)?\.faa(\.gz)?$", "", os.path.basename(p))
        if len(rel) >= 3:                                   # <assembler>/<sample>/<file>
            assembler, sample = rel[-3], rel[-2]
        else:                                               # <assembler>-<sample>.faa.gz
            assembler, _, sample = stem.partition("-")
        if sample:
            out.setdefault(sample, []).append((p, f"{assembler}-{sample}"))
    if which == "assembly":
        return out
    known = set(known or []) | set(mag_proteins(results, "assembly"))
    for d in sorted(glob.glob(os.path.join(results, "**", "Annotation", "Prokka", "*", "*"), recursive=True)):
        if not os.path.isdir(d):
            continue
        bin_name = os.path.basename(d)
        faa = [f for f in glob.glob(os.path.join(d, "*.faa")) if ".tmp." not in os.path.basename(f)]  # ST-030 G5
        if not faa:
            continue
        faa.sort(key=lambda f: (not os.path.basename(f)[:-4].endswith(bin_name), f))
        parts = bin_name.split("-", 2)
        sample = _bin_sample(parts[2] if len(parts) == 3 else bin_name, known)
        out.setdefault(sample, []).append((faa[0], bin_name))
    return out


def download(url: str, dest: str) -> str:
    """curl a file (UniProt, cRAP); raises with curl's message when the download fails."""
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    r = subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", dest + ".part", url], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"download failed ({url}): {r.stderr.strip()[:200]}")
    os.replace(dest + ".part", dest)
    return dest


def uniprot_fasta(proteome_or_query: str, cache: str) -> str:
    """A UniProt proteome (UP…) or any UniProtKB query, downloaded once into `cache`."""
    q = proteome_or_query.strip()
    query = f"proteome:{q}" if re.fullmatch(r"UP\d{9,}", q) else q
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", q)[:80]
    dest = os.path.join(cache, f"uniprot_{name}.fasta")
    if not os.path.exists(dest):
        from urllib.parse import quote
        download(UNIPROT.format(query=quote(query, safe=":")), dest)
    return dest


def build(outdir: str, *, mag_results: str | None = None, mag_source: str = "assembly",
          shared: list[str] | None = None, uniprot: list[str] | None = None, contaminants: bool | str = True,
          samples: list[str] | None = None, cache: str | None = None) -> pd.DataFrame:
    """Write the per-sample and pooled databases. `mag_results`: nf-core/mag results folder (proteins per sample);
    `shared`: FASTA files added to every sample; `uniprot`: proteome IDs or UniProtKB queries added to every sample;
    `contaminants`: True (cRAP, downloaded), a FASTA path, or False; `samples`: only these (default: every sample
    with proteins, or 'all' when there are only shared sources). Returns the summary table."""
    os.makedirs(outdir, exist_ok=True)
    cache = cache or os.path.join(outdir, "downloads")
    per_sample = mag_proteins(mag_results, mag_source, set(samples or [])) if mag_results else {}
    if mag_results and not per_sample:
        where = "Annotation/Prodigal/…/*.faa.gz" if mag_source == "assembly" else "Annotation/Prokka/<assembler>/<bin>/*.faa"
        raise ValueError(f"no protein files ({where}) in {mag_results}: was the mag run made with protein "
                         f"prediction? Try the other source ('assembly' or 'bins').")
    if samples:
        missing = sorted(set(samples) - set(per_sample)) if per_sample else []
        if missing:
            raise ValueError(f"no proteins for these samples in the mag results: {', '.join(missing)} "
                             f"(found: {', '.join(sorted(per_sample)) or 'none'})")
        per_sample = {s: per_sample[s] for s in samples} if per_sample else {s: [] for s in samples}
    common: list[tuple[str, str]] = [(p, "user") for p in (shared or [])]
    common += [(uniprot_fasta(u, cache), "uniprot") for u in (uniprot or [])]
    if contaminants:
        crap = contaminants if isinstance(contaminants, str) else os.path.join(cache, "crap.fasta")
        if contaminants is True and not os.path.exists(crap):
            download(CRAP_URL, crap)
        common.append((crap, "contaminant"))
    if not per_sample and not [c for c in common if c[1] != "contaminant"]:
        raise ValueError("no proteins to build from: give mag results, FASTA files or UniProt proteomes")
    if not per_sample:
        per_sample = {"all": []}

    rows, maps = [], []
    shared_listed: set[str] = set()
    also_in: dict[str, list[str]] = {}       # identical proteins of other bins/assemblies of the sample (ST-032 N4)
    pooled_seen: set[bytes] = set()
    pooled = open(os.path.join(outdir, "all_samples.fasta"), "w", encoding="utf-8")
    for sample, files in per_sample.items():
        seen: dict[bytes, str] = {}
        counts = {"sample": 0, "shared": 0, "contaminant": 0, "duplicates": 0}
        with open(os.path.join(outdir, f"{sample}.fasta"), "w", encoding="utf-8") as fh:
            sources = [(p, "mag_" + mag_source, tag) for p, tag in files] + [(p, src, src) for p, src in common]
            for path, source, tag in sources:
                for head, seq in read_fasta(path):
                    if not seq:
                        continue
                    h = hashlib.md5(seq.encode()).digest()
                    orig = head.split()[0]
                    if h in seen:
                        counts["duplicates"] += 1
                        if source.startswith("mag") and seen[h].startswith(f"{sample}_") and \
                                not seen[h].startswith(f"{sample}_{tag}_") and tag not in also_in.get(seen[h], []):
                            also_in.setdefault(seen[h], []).append(tag)
                        continue
                    if source == "contaminant":
                        acc = "CONTAM_" + orig.replace("|", "_").strip("_")     # >sp|ALBU_BOVIN| (ST-032 N5)
                    elif source.startswith("mag"):
                        acc = f"{sample}_{tag}_{orig}"
                    else:
                        acc = orig
                    acc = re.sub(r"\s+", "_", acc)
                    seen[h] = acc
                    counts["contaminant" if source == "contaminant" else "sample" if source.startswith("mag")
                           else "shared"] += 1
                    fh.write(f">{acc} {head[len(orig):].strip()}\n".rstrip() + "\n")
                    for i in range(0, len(seq), 60):
                        fh.write(seq[i:i + 60] + "\n")
                    if source.startswith("mag"):
                        maps.append((acc, sample, source, tag, orig, h.hex()))
                    elif acc not in shared_listed:      # shared and contaminant proteins once, sample '*' (ST-030 G3)
                        shared_listed.add(acc)
                        maps.append((acc, "*", source, "", orig, h.hex()))
                    if h not in pooled_seen:
                        pooled_seen.add(h)
                        pooled.write(f">{acc}\n{seq}\n")
        n = sum(v for k, v in counts.items() if k != "duplicates")
        rows.append({"sample": sample, "proteins": n, "from the sample": counts["sample"], "shared": counts["shared"],
                     "contaminants": counts["contaminant"], "identical sequences merged": counts["duplicates"],
                     "size_MB": round(os.path.getsize(os.path.join(outdir, f"{sample}.fasta")) / 1e6, 1)})
    pooled.close()
    summary = pd.DataFrame(rows)
    summary.loc[len(summary)] = {"sample": "all_samples (pooled)", "proteins": len(pooled_seen),
                                 "size_MB": round(os.path.getsize(os.path.join(outdir, "all_samples.fasta")) / 1e6, 1)}
    summary.to_csv(os.path.join(outdir, "database_summary.tsv"), sep="\t", index=False)
    pmap = pd.DataFrame(maps, columns=["accession", "sample", "source", "mag_or_bin", "original_id", "sequence_md5"])
    pmap["also_in"] = pmap["accession"].map(lambda a: ";".join(also_in.get(a, [])))
    pmap.to_csv(os.path.join(outdir, "protein_map.tsv"), sep="\t", index=False)
    if mag_results:
        protein_taxonomy(outdir, mag_results)          # proteins → MAG → GTDB-Tk lineage (D-051)
    return summary


def warnings_for(summary: pd.DataFrame) -> list[str]:
    out = []
    big = summary[summary["proteins"] > LARGE]
    if len(big):
        out.append(f"{', '.join(big['sample'].astype(str))}: more than {LARGE:,} proteins. Large databases make "
                   "peptide identification less sensitive (target-decoy FDR); search each sample against its own "
                   "database, or use a two-step search.")
    return out


# ---- proteins → MAGs → GTDB-Tk taxonomy (link the metaproteome to the genomes; D-051)

def _bin_name(path: str) -> str:
    return re.sub(r"\.(fa|fna|fasta)(\.gz)?$", "", os.path.basename(path))


def mag_classification(results: str) -> dict[str, str]:
    """{bin: GTDB-Tk classification} from nf-core/mag's Taxonomy/GTDB-Tk/gtdbtk_summary.tsv (user_genome '<bin>.fa');
    unclassified bins ('Unclassified', empty) are left out."""
    out: dict[str, str] = {}
    for p in sorted(glob.glob(os.path.join(results, "**", "GTDB-Tk", "*summary*.tsv"), recursive=True)):
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        if {"user_genome", "classification"} <= set(t.columns):
            for g, c in zip(t["user_genome"], t["classification"]):
                if c and not c.lower().startswith("unclassified"):
                    out[_bin_name(g)] = c
    return out


def contig_bins(results: str) -> dict[str, list[str]]:
    """{contig: [bins]} from the bin FASTA files (GenomeBinning/<binner>/bins/*.fa[.gz]). If DAS Tool refined the bins,
    only its bins are used; otherwise every binner's (a contig may sit in a MetaBAT2 and a MaxBin2 bin of the same
    genome). MetaBAT2 'unbinned' and MaxBin2 'noclass' sets are not genomes and are skipped."""
    files = [f for f in glob.glob(os.path.join(results, "**", "GenomeBinning", "**", "bins", "*.f*a*"), recursive=True)
             if re.search(r"\.(fa|fna|fasta)(\.gz)?$", f) and not re.search(r"unbinned|noclass", os.path.basename(f))]
    das = [f for f in files if "DASTool" in f]
    out: dict[str, list[str]] = {}
    for f in sorted(das or files):
        b = _bin_name(f)
        for head, _ in read_fasta(f):
            out.setdefault(head.split()[0], []).append(b)
    return out


def _contig_of(protein_id: str) -> str:
    return protein_id.rsplit("_", 1)[0]          # Prodigal: <contig>_<n>


def lca(classifications: list[str]) -> dict[str, str | None]:
    """Lowest common ancestor of GTDB lineages: ranks shared by all, None from the first disagreement or gap."""
    from .taxonomy import RANKS, taxonomy_table
    t = taxonomy_table(pd.Series(classifications, index=range(len(classifications))))
    out: dict[str, str | None] = {}
    agree = True
    for r in RANKS:
        vals = set(t[r]) if r in t.columns else {None}
        v = vals.pop() if len(vals) == 1 else None
        agree = agree and v is not None and v == v
        out[r] = v if agree else None
    return out


def protein_taxonomy(outdir: str, mag_results: str) -> pd.DataFrame | None:
    """`protein_taxonomy.tsv` next to `protein_map.tsv`: every protein from the MAG data with its MAG(s) and the
    GTDB-Tk lineage (LCA when several MAGs). Bins mode: the protein's bin and `also_in`; assembly mode: the bins that
    contain the protein's contig. Proteins on unbinned contigs keep an empty MAG. None if mag has no GTDB-Tk result."""
    cls = mag_classification(mag_results)
    if not cls:
        return None
    from .taxonomy import RANKS
    m = pd.read_csv(os.path.join(outdir, "protein_map.tsv"), sep="\t", dtype=str, keep_default_na=False)
    m = m[m["source"].str.startswith("mag")]
    cb = contig_bins(mag_results) if (m["source"] == "mag_assembly").any() else {}
    rows = []
    for acc, src, tag, orig, also in zip(m["accession"], m["source"], m["mag_or_bin"], m["original_id"], m["also_in"]
                                         if "also_in" in m.columns else [""] * len(m)):
        if src == "mag_bins":
            bins = [tag] + [b for b in also.split(";") if b]
        else:
            bins = cb.get(_contig_of(orig), [])
        known = sorted({b for b in bins if b in cls})
        tax = lca([cls[b] for b in known]) if known else {r: None for r in RANKS}
        rows.append({"accession": acc, "mag": ";".join(sorted(set(bins))), "classified_mags": len(known), **tax})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(outdir, "protein_taxonomy.tsv"), sep="\t", index=False)
    return out

