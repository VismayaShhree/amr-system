"""Paths, URLs, cache TTLs, and pathogen synonyms."""

from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
CACHE_DIR = DATA_DIR / "cache"
DB_PATH = DATA_DIR / "amr.db"
REPORT_DIR = DATA_DIR / "reports"

CACHE_TTL_DAYS = {
    "apd": 30,
    "dramp": 30,
    "dbaasp": 30,
    "chembl": 14,
    "glass": 90,
}

# Data source URLs
URLS = {
    "apd_fasta": "https://aps.unmc.edu/assets/sequences/APD_sequence_release_09142020.fasta",
    "dramp_general": "https://ndownloader.figshare.com/files/49808610",
    "dbaasp_api": "https://dbaasp.org/api/v2",
    "glass_csv": "https://raw.githubusercontent.com/qleclerc/GLASS2022/master/compiled_WHO_GLASS_2022.csv",
}

DBAASP_PAGE_SIZE = 200
DBAASP_DELAY = 0.5  # seconds between API requests

# 8 WHO GLASS priority pathogens
PRIORITY_PATHOGENS = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Staphylococcus aureus",
    "Streptococcus pneumoniae",
    "Acinetobacter baumannii",
    "Pseudomonas aeruginosa",
    "Salmonella",
    "Neisseria gonorrhoeae",
]

PATHOGEN_SYNONYMS: dict[str, list[str]] = {
    "Escherichia coli": ["E. coli", "E.coli", "ECOLI"],
    "Staphylococcus aureus": ["S. aureus", "S.aureus", "MRSA", "MSSA", "Staph aureus"],
    "Klebsiella pneumoniae": ["K. pneumoniae", "K.pneumoniae"],
    "Pseudomonas aeruginosa": ["P. aeruginosa", "P.aeruginosa"],
    "Acinetobacter baumannii": ["A. baumannii", "A.baumannii"],
    "Streptococcus pneumoniae": ["S. pneumoniae", "S.pneumoniae"],
    "Salmonella": ["Salmonella spp.", "Salmonella enterica", "S. enterica"],
    "Neisseria gonorrhoeae": ["N. gonorrhoeae", "N.gonorrhoeae"],
}

# Reverse lookup: synonym -> canonical name
_SYNONYM_MAP: dict[str, str] = {}
for canonical, aliases in PATHOGEN_SYNONYMS.items():
    _SYNONYM_MAP[canonical.lower()] = canonical
    for alias in aliases:
        _SYNONYM_MAP[alias.lower()] = canonical


def normalize_organism(name: str) -> str:
    """Map an organism name to its canonical GLASS form."""
    key = name.strip().lower()
    if key in _SYNONYM_MAP:
        return _SYNONYM_MAP[key]
    # Genus-level fallback
    genus = key.split()[0] if " " in key else key
    for canonical in PRIORITY_PATHOGENS:
        if canonical.lower().startswith(genus):
            return canonical
    return name.strip()

DEFAULT_RESISTANCE_THRESHOLD = 50.0  # percent
DEFAULT_TOP_N = 20
