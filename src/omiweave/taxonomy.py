"""Taxonomy parsing and harmonisation.

All layers are mapped onto the same seven ranks so that amplicon OTUs, read
profiles, MAGs and isolates can be compared at any rank.
"""
from __future__ import annotations

import re

import pandas as pd

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]

_PREFIX = {
    "d": "domain", "k": "domain", "p": "phylum", "c": "class", "o": "order",
    "f": "family", "g": "genus", "s": "species",
}
# Column names used by common tools, mapped to our ranks.
_COLUMN_ALIASES = {
    "domain": "domain", "kingdom": "domain", "superkingdom": "domain",
    "phylum": "phylum", "class": "class", "order": "order", "family": "family",
    "genus": "genus", "species": "species",
}
_EMPTY = {"", "nan", "none", "na", "unassigned", "unclassified", "unknown", "__"}
# Database placeholders that are not real taxa at that rank (D-013): SILVA 'Incertae_Sedis',
# UNITE '<X>_gen_Incertae_sedis', 'uncultured', mothur '<X>_unclassified', 'metagenome', ...
_PLACEHOLDER = re.compile(
    r"(incertae[_ ]?sedis|^uncultured|^unidentified|^unknown|unclassified|^metagenome|"
    r"^ambiguous[_ ]taxa|^environmental[_ ]sample|^unassigned)", re.IGNORECASE)


def is_placeholder(name: str) -> bool:
    return bool(_PLACEHOLDER.search(name))


def _clean(name: object) -> str | None:
    """Taxon name without rank prefix; None for empty values and database placeholders."""
    if name is None or (isinstance(name, float) and pd.isna(name)):
        return None
    s = str(name).strip().strip('"').strip()
    s = re.sub(r"^[dkpcofgst]__", "", s)
    if s.lower() in _EMPTY or s == "" or is_placeholder(s):
        return None
    return s


def strip_gtdb_suffix(name: str) -> str:
    """'Clostridium_J' -> 'Clostridium', 'Bacillus_A paranthracis' -> 'Bacillus paranthracis'
    (GTDB splits polyphyletic NCBI taxa with alphabetic suffixes)."""
    return re.sub(r"_[A-Z]{1,2}(?=$|\s)", "", str(name))


def parse_taxonomy_string(text: object) -> dict[str, str | None]:
    """Parse 'd__Bacteria;p__Firmicutes;...' (SILVA/GTDB/QIIME2), 'k__..|p__..'
    (MetaPhlAn) or an unprefixed positional lineage."""
    out: dict[str, str | None] = {r: None for r in RANKS}
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return out
    parts = [p.strip() for p in re.split(r"[;|]", str(text)) if p.strip()]
    prefixed = any(re.match(r"^[dkpcofgst]__", p) for p in parts)
    if prefixed:
        for p in parts:
            m = re.match(r"^([dkpcofgs])__(.*)$", p)
            if m:
                out[_PREFIX[m.group(1)]] = _clean(m.group(2))
    else:
        for rank, p in zip(RANKS, parts):
            out[rank] = _clean(p)
    return out


RANK_COLUMN_NAMES = set(_COLUMN_ALIASES)


def taxonomy_from_columns(df: pd.DataFrame) -> pd.DataFrame | None:
    """Return a rank table if df has rank-named columns (Emu, MetaXplore, DADA2)."""
    cols = {c: _COLUMN_ALIASES[c.lower()] for c in df.columns if c.lower() in _COLUMN_ALIASES}
    if not cols:
        return None
    tax = pd.DataFrame(index=df.index, columns=RANKS, dtype=object)
    for c, r in cols.items():
        tax[r] = df[c].map(_clean)
    return tax


def taxonomy_table(obj: pd.Series | pd.DataFrame) -> pd.DataFrame:
    """Build a rank table from a Series of lineage strings or a DataFrame."""
    if isinstance(obj, pd.DataFrame):
        tab = taxonomy_from_columns(obj)
        if tab is not None:
            return tab
        # Single lineage column (e.g. 'Taxon' in QIIME2, 'classification' in GTDB-Tk)
        for c in ["taxonomy", "Taxon", "taxon", "classification", "lineage", "Taxonomy"]:
            if c in obj.columns:
                return taxonomy_table(obj[c])
        return taxonomy_table(obj.iloc[:, 0])
    rows = [parse_taxonomy_string(v) for v in obj.values]
    return pd.DataFrame(rows, index=obj.index, columns=RANKS)


UNASSIGNED = "Unassigned"


def unclassified_label(name: str, rank: str) -> str:
    return f"{name} ({rank}) unclassified"


def is_resolved(label: str) -> bool:
    """True if a label from label_at_rank is a real taxon at the requested rank."""
    return label != UNASSIGNED and not label.endswith(") unclassified")


def label_at_rank(tax: pd.DataFrame, rank: str) -> pd.Series:
    """Name of each feature at `rank` (D-013). A feature not resolved to `rank` is
    labelled with its deepest real assignment, e.g. 'Bathyarchaeia (class) unclassified',
    so lineages stay separate groups and are analysed like any taxon. Features with no
    assignment below domain are pooled as 'Unassigned'."""
    if rank not in RANKS:
        raise ValueError(f"rank must be one of {RANKS}")
    idx = RANKS.index(rank)

    def named(v) -> bool:
        # missing values may arrive as None, NaN or, after categorical round trips with older
        # pandas/anndata, the strings 'None'/'nan' (CI, Python 3.10)
        return isinstance(v, str) and v not in {"", "None", "nan", "NaN", "<NA>"}
    labels = []
    cols = {r: tax[r].astype(object).tolist() for r in RANKS}
    for i in range(len(tax)):
        val = cols[rank][i]
        if named(val):
            labels.append(val)
            continue
        label = UNASSIGNED
        for r in reversed(RANKS[1:idx]):          # deepest assigned rank below domain
            if named(cols[r][i]):
                label = unclassified_label(cols[r][i], r)
                break
        labels.append(label)
    return pd.Series(labels, index=tax.index)


# ----------------------------------------------------------- cross-database names
# NCBI/LPSN phylum names valid since 2021 and the older names still used by SILVA <= 138 and NCBI
# taxonomies in many pipelines (Oren & Garrity 2021). Harmonised to the new names.
PHYLUM_SYNONYMS = {
    "firmicutes": "Bacillota", "proteobacteria": "Pseudomonadota", "bacteroidetes": "Bacteroidota",
    "actinobacteria": "Actinomycetota", "chloroflexi": "Chloroflexota", "cyanobacteria": "Cyanobacteriota",
    "spirochaetes": "Spirochaetota", "tenericutes": "Mycoplasmatota", "verrucomicrobia": "Verrucomicrobiota",
    "planctomycetes": "Planctomycetota", "acidobacteria": "Acidobacteriota", "fusobacteria": "Fusobacteriota",
    "thermotogae": "Thermotogota", "deinococcus-thermus": "Deinococcota", "nitrospirae": "Nitrospirota",
    "chlorobi": "Chlorobiota", "gemmatimonadetes": "Gemmatimonadota", "synergistetes": "Synergistota",
    "aquificae": "Aquificota", "lentisphaerae": "Lentisphaerota",
    "crenarchaeota": "Thermoproteota", "thaumarchaeota": "Nitrososphaerota",
}   # Euryarchaeota is not mapped: GTDB splits it into several phyla (Halobacteriota, Methanobacteriota, ...)


def harmonise_name(name: str, rank: str | None = None) -> str:
    """Name comparable across SILVA, NCBI and GTDB (used only when layers are compared):
    'Clostridium_sensu_stricto_1' -> 'Clostridium', '[Eubacterium]_coprostanoligenes_group' ->
    'Eubacterium coprostanoligenes', 'Candidatus Methanoperedens' -> 'Methanoperedens',
    'Clostridium_J' -> 'Clostridium', 'Escherichia_coli' -> 'Escherichia coli', phylum synonyms ->
    current names. Labels such as 'X (family) unclassified' keep their form with X harmonised."""
    s = str(name)
    m = re.match(r"^(.*) \((\w+)\) unclassified$", s)
    if m:
        return f"{harmonise_name(m.group(1), m.group(2))} ({m.group(2)}) unclassified"
    if s == UNASSIGNED:
        return s
    s = re.sub(r"^(Candidatus|Ca\.)[ _]+", "", s)
    s = s.replace("[", "").replace("]", "")
    s = re.sub(r"_sensu_stricto(_\d+)?$", "", s)
    s = re.sub(r"_group$", "", s)
    # only for a single Latin genus name (ST-012 G1/G2): 'Clostridium_J', 'Ruminococcus_1', SILVA strain clusters
    # 'Synechococcus_CC9902' -> genus; placeholder clades keep their suffix ('Subgroup_10', 'Marine_Benthic_Group_A')
    m = re.match(r"^([A-Z][a-z]{3,})_([A-Z]{1,2}|\d+|[A-Z]+[-]?[A-Z]*\d[\w-]*)((?:[ _].*)?)$", s)
    if m and m.group(1).lower() not in {"subgroup", "group", "clade", "lineage", "cluster", "candidate", "marine"}:
        s = m.group(1) + m.group(3)
    s = re.sub(r"[_\s]+", " ", s).strip()
    if rank == "phylum" or (rank is None and s.lower() in PHYLUM_SYNONYMS):
        s = PHYLUM_SYNONYMS.get(s.lower(), s)
    return s
