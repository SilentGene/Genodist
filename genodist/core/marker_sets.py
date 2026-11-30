# SPDX-License-Identifier: AGPL-3.0-or-later
"""Definitions of the supported marker-gene sets (which HMMs, and how to search them).

* ``bac120`` / ``ar53``: GTDB marker sets, as defined in GTDB-Tk (``gtdbtk/config/common.py``,
  Ecogenomics/GTDBTk master, retrieved 2026-11-30): bac120 = 6 Pfam + 114 TIGRFAM,
  ar53 = 12 Pfam + 41 TIGRFAM. Models from Pfam 33.1 and TIGRFAM 15.0, as used by GTDB-Tk.
* ``ubcg``: the 92 UBCG genes (Na et al. 2018, J Microbiol 56:280; gene table from
  https://kb.ezbiocloud.net/home/science-blogs/profile/ubcg-set). UBCG ships its own models;
  here each gene is searched with the TIGRFAM model listed for it (Pfam when no TIGRFAM model
  is listed), so this is a re-implementation of the gene set, not of the UBCG pipeline.
* ``cog27``: the 27 top-ranked vertically evolving markers of Moody et al. (2022) eLife 11:e66695
  (Supplementary file 4, sheet 27Top_v3). HMMs are built from the authors' curated sequences
  (figshare doi:10.6084/m9.figshare.13395470, CC BY 4.0) by ``genodist download markers``.
* ``cog25``: the authors' 25-marker set = cog27 without COG0480 (EF-G; paralogous copies in
  Bacteria) and COG5257 (eIF-2 gamma; absent from Bacteria, where it hits EF-Tu). Recommended
  for bacterial data sets.

Multi-copy markers: for the GTDB sets a marker found in several copies is used only if all copies
are identical, otherwise it is treated as missing (as GTDB-Tk); other sets use the best-scoring copy.

Search cutoffs follow the source: TIGRFAM ``--cut_nc`` and Pfam ``--cut_ga`` (as GTDB-Tk),
COG HMMs ``-E 1e-5`` (as Moody et al.).
"""

from dataclasses import dataclass

# Search mode per HMM source; also the file name of the source's HMM library in the database dir
SOURCES = {
    "tigrfam": ["--cut_nc"],
    "pfam": ["--cut_ga"],
    "cog27": ["-E", "1e-5"],
}


@dataclass(frozen=True)
class Marker:
    id: str  # HMM accession without version (PF00380, TIGR00006, COG0016)
    source: str  # key of SOURCES
    name: str = ""  # gene name / description


def _source(acc: str) -> str:
    return "pfam" if acc.startswith("PF") else "tigrfam" if acc.startswith("TIGR") else "cog27"


# Pfam accessions with the versions used by GTDB-Tk (checked against Pfam 33.1 on download)
GTDB_PFAM_VERSIONS = {
    "PF00380": "PF00380.20", "PF00410": "PF00410.20", "PF00466": "PF00466.21", "PF00687": "PF00687.22", "PF00827": "PF00827.18", "PF00900": "PF00900.21", "PF01000": "PF01000.27", "PF01015": "PF01015.19", "PF01025": "PF01025.20", "PF01090": "PF01090.20", "PF01200": "PF01200.19", "PF01280": "PF01280.21", "PF02576": "PF02576.18", "PF03726": "PF03726.15", "PF04919": "PF04919.13", "PF07541": "PF07541.13",
}

_BAC120 = [
    "PF00380", "PF00410", "PF00466", "PF01025", "PF02576", "PF03726",
    "TIGR00006", "TIGR00019", "TIGR00020", "TIGR00029", "TIGR00043", "TIGR00054",
    "TIGR00059", "TIGR00061", "TIGR00064", "TIGR00065", "TIGR00082", "TIGR00083",
    "TIGR00084", "TIGR00086", "TIGR00088", "TIGR00090", "TIGR00092", "TIGR00095",
    "TIGR00115", "TIGR00116", "TIGR00138", "TIGR00158", "TIGR00166", "TIGR00168",
    "TIGR00186", "TIGR00194", "TIGR00250", "TIGR00337", "TIGR00344", "TIGR00362",
    "TIGR00382", "TIGR00392", "TIGR00396", "TIGR00398", "TIGR00414", "TIGR00416",
    "TIGR00420", "TIGR00431", "TIGR00435", "TIGR00436", "TIGR00442", "TIGR00445",
    "TIGR00456", "TIGR00459", "TIGR00460", "TIGR00468", "TIGR00472", "TIGR00487",
    "TIGR00496", "TIGR00539", "TIGR00580", "TIGR00593", "TIGR00615", "TIGR00631",
    "TIGR00634", "TIGR00635", "TIGR00643", "TIGR00663", "TIGR00717", "TIGR00755",
    "TIGR00810", "TIGR00922", "TIGR00928", "TIGR00959", "TIGR00963", "TIGR00964",
    "TIGR00967", "TIGR01009", "TIGR01011", "TIGR01017", "TIGR01021", "TIGR01029",
    "TIGR01032", "TIGR01039", "TIGR01044", "TIGR01059", "TIGR01063", "TIGR01066",
    "TIGR01071", "TIGR01079", "TIGR01082", "TIGR01087", "TIGR01128", "TIGR01146",
    "TIGR01164", "TIGR01169", "TIGR01171", "TIGR01302", "TIGR01391", "TIGR01393",
    "TIGR01394", "TIGR01510", "TIGR01632", "TIGR01951", "TIGR01953", "TIGR02012",
    "TIGR02013", "TIGR02027", "TIGR02075", "TIGR02191", "TIGR02273", "TIGR02350",
    "TIGR02386", "TIGR02397", "TIGR02432", "TIGR02729", "TIGR03263", "TIGR03594",
    "TIGR03625", "TIGR03632", "TIGR03654", "TIGR03723", "TIGR03725", "TIGR03953",
]
_AR53 = [
    "PF04919", "PF07541", "PF01000", "PF00687", "PF00466", "PF00827",
    "PF01280", "PF01090", "PF01200", "PF01015", "PF00900", "PF00410",
    "TIGR00037", "TIGR00064", "TIGR00111", "TIGR00134", "TIGR00279", "TIGR00291",
    "TIGR00323", "TIGR00335", "TIGR00373", "TIGR00405", "TIGR00448", "TIGR00483",
    "TIGR00491", "TIGR00522", "TIGR00967", "TIGR00982", "TIGR01008", "TIGR01012",
    "TIGR01018", "TIGR01020", "TIGR01028", "TIGR01046", "TIGR01052", "TIGR01171",
    "TIGR01213", "TIGR01952", "TIGR02236", "TIGR02338", "TIGR02389", "TIGR02390",
    "TIGR03626", "TIGR03627", "TIGR03628", "TIGR03629", "TIGR03670", "TIGR03671",
    "TIGR03672", "TIGR03673", "TIGR03674", "TIGR03676", "TIGR03680",
]
# (gene, COG, HMM accession)
_UBCG = [
    ("alaS", "COG0013", "TIGR00344"),
    ("argS", "COG0018", "TIGR00456"),
    ("aspS", "COG0173", "TIGR00459"),
    ("cgtA", "COG0536", "TIGR02729"),
    ("coaE", "COG0237", "TIGR00152"),
    ("cysS", "COG0215", "TIGR00435"),
    ("dnaA", "COG0593", "TIGR00362"),
    ("dnaG", "COG0358", "TIGR01391"),
    ("dnaX", "COG2812", "TIGR02397"),
    ("engA", "COG1160", "TIGR03594"),
    ("ffh", "COG0541", "TIGR00959"),
    ("fmt", "COG0223", "TIGR00460"),
    ("frr", "COG0233", "TIGR00496"),
    ("ftsY", "COG0552", "TIGR00064"),
    ("gmk", "COG0194", "TIGR03263"),
    ("hisS", "COG0124", "TIGR00442"),
    ("ileS", "COG0060", "TIGR00392"),
    ("infB", "COG0532", "TIGR00487"),
    ("infC", "COG0290", "TIGR00168"),
    ("ksgA", "COG0030", "TIGR00755"),
    ("lepA", "COG0481", "TIGR01393"),
    ("leuS", "COG0495", "TIGR00396"),
    ("ligA", "COG0272", "TIGR00575"),
    ("nusA", "COG0195", "TIGR01953"),
    ("nusG", "COG0250", "TIGR00922"),
    ("pgk", "COG0126", "PF00162"),
    ("pheS", "COG0016", "TIGR00468"),
    ("pheT", "COG0073", "TIGR00472"),
    ("prfA", "COG0216", "TIGR00019"),
    ("pyrG", "COG0504", "TIGR00337"),
    ("recA", "COG0468", "TIGR02012"),
    ("rbfA", "COG0858", "TIGR00082"),
    ("rnc", "COG0571", "TIGR02191"),
    ("rplA", "COG0081", "TIGR01169"),
    ("rplB", "COG0090", "TIGR01171"),
    ("rplC", "COG0087", "TIGR03625"),
    ("rplD", "COG0088", "TIGR03953"),
    ("rplE", "COG0094", "PF00281"),
    ("rplF", "COG0097", "TIGR03654"),
    ("rplI", "COG0359", "TIGR00158"),
    ("rplJ", "COG0244", "PF00466"),
    ("rplK", "COG0080", "TIGR01632"),
    ("rplL", "COG0222", "TIGR00855"),
    ("rplM", "COG0102", "TIGR01066"),
    ("rplN", "COG0093", "TIGR01067"),
    ("rplO", "COG0200", "TIGR01071"),
    ("rplP", "COG0197", "TIGR01164"),
    ("rplQ", "COG0203", "TIGR00059"),
    ("rplR", "COG0256", "TIGR00060"),
    ("rplS", "COG0335", "TIGR01024"),
    ("rplT", "COG0292", "TIGR01032"),
    ("rplU", "COG0261", "TIGR00061"),
    ("rplV", "COG0091", "TIGR01044"),
    ("rplW", "COG0089", "PF00276"),
    ("rplX", "COG0198", "TIGR01079"),
    ("rpmA", "COG0211", "TIGR00062"),
    ("rpmC", "COG0255", "TIGR00012"),
    ("rpmI", "COG0291", "TIGR00001"),
    ("rpoA", "COG0202", "TIGR02027"),
    ("rpoB", "COG0085", "TIGR02013"),
    ("rpoC", "COG0086", "TIGR02386"),
    ("rpsB", "COG0052", "TIGR01011"),
    ("rpsC", "COG0092", "TIGR01009"),
    ("rpsD", "COG0522", "TIGR01017"),
    ("rpsE", "COG0098", "TIGR01021"),
    ("rpsF", "COG0360", "TIGR00166"),
    ("rpsG", "COG0049", "TIGR01029"),
    ("rpsH", "COG0096", "PF00410"),
    ("rpsI", "COG0103", "PF00380"),
    ("rpsJ", "COG0051", "TIGR01049"),
    ("rpsK", "COG0100", "TIGR03632"),
    ("rpsL", "COG0048", "TIGR00981"),
    ("rpsM", "COG0099", "TIGR03631"),
    ("rpsO", "COG0184", "TIGR00952"),
    ("rpsP", "COG0228", "TIGR00002"),
    ("rpsQ", "COG0186", "TIGR03635"),
    ("rpsR", "COG0238", "TIGR00165"),
    ("rpsS", "COG0185", "TIGR01050"),
    ("rpsT", "COG0268", "TIGR00029"),
    ("secA", "COG0653", "TIGR00963"),
    ("secG", "COG1314", "TIGR00810"),
    ("secY", "COG0201", "TIGR00967"),
    ("serS", "COG0172", "TIGR00414"),
    ("smpB", "COG0691", "TIGR00086"),
    ("tig", "COG0544", "TIGR00115"),
    ("tilS", "COG0037", "TIGR02432"),
    ("truB", "COG0130", "TIGR00431"),
    ("tsaD", "COG0533", "TIGR03723"),
    ("tsf", "COG0264", "TIGR00116"),
    ("uvrB", "COG0556", "TIGR00631"),
    ("ybeY", "COG0319", "TIGR00043"),
    ("ychF", "COG0012", "TIGR00092"),
]
# (COG, gene, description)
_COG27 = [
    ("COG0016", "PheS", "Phenylalanyl-tRNA synthetase alpha subunit"),
    ("COG0049", "RpsG", "Ribosomal protein S7"),
    ("COG0051", "RpsJ", "Ribosomal protein S10"),
    ("COG0052", "RpsB", "Ribosomal protein S2"),
    ("COG0064", "GatB", "Asp-tRNAAsn/Glu-tRNAGln amidotransferase B subunit"),
    ("COG0081", "RplA", "Ribosomal protein L1"),
    ("COG0085", "RpoB", "DNA-directed RNA polymerase, beta subunit/140 kD subunit"),
    ("COG0086", "RpoC", "DNA-directed RNA polymerase, beta' subunit/160 kD subunit"),
    ("COG0087", "RplC", "Ribosomal protein L3"),
    ("COG0090", "RplB", "Ribosomal protein L2"),
    ("COG0091", "RplV", "Ribosomal protein L22"),
    ("COG0092", "RpsC", "Ribosomal protein S3"),
    ("COG0093", "RplN", "Ribosomal protein L14"),
    ("COG0094", "RplE", "Ribosomal protein L5"),
    ("COG0096", "RpsH", "Ribosomal protein S8"),
    ("COG0098", "RpsE", "Ribosomal protein S5"),
    ("COG0099", "RpsM", "Ribosomal protein S13"),
    ("COG0100", "RpsK", "Ribosomal protein S11"),
    ("COG0103", "RpsI", "Ribosomal protein S9"),
    ("COG0201", "SecY", "Preprotein translocase subunit SecY"),
    ("COG0202", "RpoA", "DNA-directed RNA polymerase, alpha subunit/40 kD subunit"),
    ("COG0480", "FusA", "Translation elongation factor EF-G, a GTPase"),
    ("COG0532", "InfB", "Translation initiation factor IF-2, a GTPase"),
    ("COG0533", "TsaD", "tRNA A37 threonylcarbamoyltransferase TsaD"),
    ("COG0541", "Ffh", "Signal recognition particle GTPase"),
    ("COG0552", "FtsY", "Signal recognition particle GTPase FtsY"),
    ("COG5257", "GCD11", "Translation initiation factor 2, gamma subunit (eIF-2gamma; GTPase)"),
]

MARKER_SETS: dict[str, list[Marker]] = {
    "bac120": [Marker(a, _source(a)) for a in _BAC120],
    "ar53": [Marker(a, _source(a)) for a in _AR53],
    "ubcg": [Marker(acc, _source(acc), gene) for gene, _cog, acc in _UBCG],
    "cog27": [Marker(cog, "cog27", f"{gene} - {desc}") for cog, gene, desc in _COG27],
}
MARKER_SETS["cog25"] = [m for m in MARKER_SETS["cog27"] if m.id not in ("COG0480", "COG5257")]
SET_LABELS = {
    "bac120": "GTDB bac120",
    "ar53": "GTDB ar53",
    "ubcg": "UBCG",
    "cog27": "COG27 (Moody et al. 2022)",
    "cog25": "COG25 (Moody et al. 2022)",
}
# Name used for output files / report metric
SET_METRIC = {"bac120": "bac120", "ar53": "ar53", "ubcg": "UBCG", "cog27": "COG27", "cog25": "COG25"}
# "gtdb": non-identical multi-copy markers are treated as missing; "best": best-scoring copy is used
MULTI_COPY_POLICY = {"bac120": "gtdb", "ar53": "gtdb", "ubcg": "best", "cog27": "best", "cog25": "best"}

assert {k: len(v) for k, v in MARKER_SETS.items()} == {"bac120": 120, "ar53": 53, "ubcg": 92, "cog27": 27, "cog25": 25}


def required_accessions(source: str) -> set[str]:
    """All accessions of one HMM source needed by any marker set."""
    return {m.id for markers in MARKER_SETS.values() for m in markers if m.source == source}
