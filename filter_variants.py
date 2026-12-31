"""Filter a Myome case export and write the kept rows.

Example:
    python3 filter_variants.py -i INPUT.csv -o OUTPUT.tsv
"""

import argparse
import csv
import json
import logging
import os
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from enum import StrEnum
from pathlib import Path
from typing import Callable, Iterable, Iterator, Optional, Sequence, TypeVar

logger = logging.getLogger(__name__)

T = TypeVar("T")

DELIMITER = "\t"
MISSING_VALUES = frozenset({"", "NA", "null", "-1"})
RCV_PATTERN = re.compile(r"RCV\d+")
CLINVAR_LABELS_PATTERN = re.compile(r"\(([^)]*)\)")

EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EUTILS_TOOL = "variant_filter"
API_KEY_ENV = "NCBI_API_KEY"
SEARCH_BATCH = 100
SUMMARY_BATCH = 200
FETCH_BATCH = 20
REQUEST_TIMEOUT_S = 60
MAX_ATTEMPTS = 5
INTERVAL_NO_KEY_S = 0.34
INTERVAL_WITH_KEY_S = 0.11
CACHE_MAX_AGE = timedelta(days=30)
NOT_FOUND = ""
DEFAULT_CACHE = Path(__file__).resolve().parent.parent / "clinvar_cache.sqlite3"

# Merged from phr151, 84 panel, and ACMG84_SF in MANE_Select_transcripts.xlsx
# (152 unique genes, zero conflicts across sheets).
MANE_SELECT_TRANSCRIPTS: dict[str, str] = {
    "ABCD1": "NM_000033",
    "ACTA2": "NM_001613",
    "ACTC1": "NM_005159",
    "ACTN2": "NM_001103",
    "ACVRL1": "NM_000020",
    "APC": "NM_000038",
    "APOB": "NM_000384",
    "ATM": "NM_000051",
    "ATP7B": "NM_000053",
    "BAG3": "NM_004281",
    "BAP1": "NM_004656",
    "BARD1": "NM_000465",
    "BMPR1A": "NM_004329",
    "BMPR2": "NM_001204",
    "BRCA1": "NM_007294",
    "BRCA2": "NM_000059",
    "BRIP1": "NM_032043",
    "BTD": "NM_001370658",
    "CACNA1C": "NM_000719",
    "CACNA1S": "NM_000069",
    "CALM1": "NM_006888",
    "CALM2": "NM_001743",
    "CALM3": "NM_005184",
    "CASQ2": "NM_001232",
    "CAV1": "NM_001753",
    "CDH1": "NM_004360",
    "CDK4": "NM_000075",
    "CDKN1B": "NM_004064",
    "CDKN2A": "NM_000077",
    "CHEK2": "NM_007194",
    "COL3A1": "NM_000090",
    "COL5A1": "NM_000093",
    "COL5A2": "NM_000393",
    "CRYAB": "NM_001289808",
    "CSRP3": "NM_003476",
    "CYP27A1": "NM_000784",
    "DES": "NM_001927",
    "DICER1": "NM_177438",
    "DMD": "NM_004006",
    "DSC2": "NM_024422",
    "DSG2": "NM_001943",
    "DSP": "NM_004415",
    "EGFR": "NM_005228",
    "EMD": "NM_000117",
    "ENG": "NM_001114753",
    "EPCAM": "NM_002354",
    "F2": "NM_000506",
    "F5": "NM_000130",
    "F9": "NM_000133",
    "FBN1": "NM_000138",
    "FH": "NM_000143",
    "FHL1": "NM_001159699",
    "FLCN": "NM_144997",
    "FLNC": "NM_001458",
    "G6PD": "NM_001360016",
    "GAA": "NM_000152",
    "GCH1": "NM_000161",
    "GDF2": "NM_016204",
    "GLA": "NM_000169",
    "GREM1": "NM_013372",
    "HAMP": "NM_021175",
    "HFE": "NM_000410",
    "HJV": "NM_213653",
    "HMBS": "NM_000190",
    "HNF1A": "NM_000545",
    "HNF1B": "NM_000458",
    "HOXB13": "NM_006361",
    "JUP": "NM_002230",
    "KCNE1": "NM_000219",
    "KCNH2": "NM_000238",
    "KCNJ2": "NM_000891",
    "KCNQ1": "NM_000218",
    "KIT": "NM_000222",
    "LAMP2": "NM_002294",
    "LDLR": "NM_000527",
    "LDLRAP1": "NM_015627",
    "LMNA": "NM_170707",
    "LZTR1": "NM_006767",
    "MAX": "NM_002382",
    "MEFV": "NM_000243",
    "MEN1": "NM_001370259",
    "MET": "NM_000245",
    "MITF": "NM_001354604",
    "MLH1": "NM_000249",
    "MSH2": "NM_000251",
    "MSH3": "NM_002439",
    "MSH6": "NM_000179",
    "MUTYH": "NM_001048174",
    "MYBPC3": "NM_000256",
    "MYH11": "NM_002474",
    "MYH7": "NM_000257",
    "MYL2": "NM_000432",
    "MYL3": "NM_000258",
    "MYLK": "NM_053025",
    "NF1": "NM_001042492",
    "NF2": "NM_000268",
    "NTHL1": "NM_002528",
    "OTC": "NM_000531",
    "PALB2": "NM_024675",
    "PCSK9": "NM_174936",
    "PDGFRA": "NM_006206",
    "PKP2": "NM_001005242",
    "PLN": "NM_002667",
    "PMS2": "NM_000535",
    "POLD1": "NM_002691",
    "POLE": "NM_006231",
    "POT1": "NM_015450",
    "PRKAG2": "NM_016203",
    "PRKG1": "NM_006258",
    "PROC": "NM_000312",
    "PROS1": "NM_000313",
    "PTEN": "NM_000314",
    "RAD51C": "NM_058216",
    "RAD51D": "NM_002878",
    "RB1": "NM_000321",
    "RBM20": "NM_001134363",
    "RET": "NM_020975",
    "RPE65": "NM_000329",
    "RYR1": "NM_000540",
    "RYR2": "NM_001035",
    "SCN5A": "NM_000335",
    "SDHAF2": "NM_017841",
    "SDHB": "NM_003000",
    "SDHC": "NM_003001",
    "SDHD": "NM_003002",
    "SERPINA1": "NM_000295",
    "SERPINC1": "NM_000488",
    "SLC40A1": "NM_014585",
    "SMAD3": "NM_005902",
    "SMAD4": "NM_005359",
    "SMAD9": "NM_001127217",
    "STK11": "NM_000455",
    "TFR2": "NM_003227",
    "TGFB2": "NM_003238",
    "TGFB3": "NM_003239",
    "TGFBR1": "NM_004612",
    "TGFBR2": "NM_003242",
    "TMEM127": "NM_017849",
    "TMEM43": "NM_024334",
    "TNNC1": "NM_003280",
    "TNNI3": "NM_000363",
    "TNNT2": "NM_001276345",
    "TP53": "NM_000546",
    "TPM1": "NM_001018005",
    "TRDN": "NM_006073",
    "TSC1": "NM_000368",
    "TSC2": "NM_000548",
    "TTN": "NM_001267550",
    "TTR": "NM_000371",
    "VCL": "NM_014000",
    "VHL": "NM_000551",
    "WT1": "NM_024426",
}


class VariantLabel(StrEnum):
    """Variant classification labels found in the ``VariantLabel`` column."""

    BENIGN = "Benign"
    LIKELY_BENIGN = "LikelyBenign"
    PATHOGENIC = "Pathogenic"
    LIKELY_PATHOGENIC = "LikelyPathogenic"
    VUS_III = "VUS_III"
    VUS_IV = "VUS_IV"
    VUS_V = "VUS_V"
    VUS_VI = "VUS_VI"
    VUS_VII = "VUS_VII"


class ClinvarClassification(StrEnum):
    """ClinVar germline classifications that cause a variant to be dropped."""

    BENIGN = "Benign"
    LIKELY_BENIGN = "Likely benign"
    BENIGN_LIKELY_BENIGN = "Benign/Likely benign"
    UNCERTAIN = "Uncertain significance"


class ClinvarSupportClassification(StrEnum):
    """ClinVar classifications that protect a variant from the PPDB filter."""

    UNCERTAIN = "Uncertain significance"
    LIKELY_PATHOGENIC = "Likely pathogenic"
    PATHOGENIC = "Pathogenic"
    PATHOGENIC_LIKELY_PATHOGENIC = "Pathogenic/Likely pathogenic"


class Column:
    """Column names (and name suffixes) used by the filters."""

    GENE = "#Gene"
    VARIANT_LABEL = "VariantLabel"
    CLINVAR = "Clinvar"
    GLOBAL_PPDB_COUNT = "GlobalPpdbDetectionCount"
    TRANSCRIPT = "Transcript"
    SUPPORTING_READS_SUFFIX = " Supporting Reads"
    TOTAL_READS_SUFFIX = " Total Reads"


@dataclass(frozen=True)
class VariantRow:
    """One variant row with the typed fields needed for filtering.

    Attributes:
        gene: Value of the ``#Gene`` column.
        variant_label: Value of the ``VariantLabel`` column.
        supporting_reads_pct: Percentage of reads supporting the variant, or
            ``None`` when missing.
        total_reads: Total read depth at the site, or ``None`` when missing.
        rcv_ids: ClinVar RCV accessions (without version) from the
            ``Clinvar`` column, in order and without repeats.
        clinvar_labels: Inline ClinVar classification labels parsed from the
            parenthesized section of the ``Clinvar`` column, in order and
            without repeats.
        global_ppdb_count: Value of ``GlobalPpdbDetectionCount``, or ``None``
            when missing.
        transcript: Transcript accession of the row, e.g. ``NM_000295``.
        fields: The original, unmodified column values used for writing.
    """

    gene: str
    variant_label: str
    supporting_reads_pct: Optional[float]
    total_reads: Optional[int]
    rcv_ids: tuple[str, ...]
    clinvar_labels: tuple[str, ...]
    global_ppdb_count: Optional[int]
    transcript: str
    fields: tuple[str, ...]

    @staticmethod
    def _parse_number(value: str) -> Optional[float]:
        """Convert a raw cell to a float.

        Args:
            value: Raw cell text.

        Returns:
            The numeric value, or ``None`` if the cell is a missing marker.

        Raises:
            ValueError: If the cell is neither a missing marker nor a number.
        """
        if value.strip() in MISSING_VALUES:
            return None
        return float(value)

    @classmethod
    def from_fields(
        cls,
        fields: list[str],
        gene_idx: int,
        label_idx: int,
        supporting_idx: int,
        total_idx: int,
        clinvar_idx: int,
        ppdb_idx: int,
        transcript_idx: int,
    ) -> "VariantRow":
        """Build a row from raw column values.

        Args:
            fields: Raw cell values, in header order.
            gene_idx: Index of the ``#Gene`` column.
            label_idx: Index of the ``VariantLabel`` column.
            supporting_idx: Index of the supporting reads (percent) column.
            total_idx: Index of the total reads column.
            clinvar_idx: Index of the ``Clinvar`` column.
            ppdb_idx: Index of the ``GlobalPpdbDetectionCount`` column.
            transcript_idx: Index of the ``Transcript`` column.

        Returns:
            The parsed row.

        Raises:
            ValueError: If a read column holds a non-numeric value.
        """
        total = cls._parse_number(fields[total_idx])
        ppdb = cls._parse_number(fields[ppdb_idx])
        rcv_ids = tuple(dict.fromkeys(RCV_PATTERN.findall(fields[clinvar_idx])))
        clinvar_labels = tuple(
            dict.fromkeys(
                label.strip()
                for group in CLINVAR_LABELS_PATTERN.findall(fields[clinvar_idx])
                for label in group.split(",")
                if label.strip()
            )
        )
        return cls(
            gene=fields[gene_idx],
            variant_label=fields[label_idx],
            supporting_reads_pct=cls._parse_number(fields[supporting_idx]),
            total_reads=None if total is None else int(total),
            rcv_ids=rcv_ids,
            clinvar_labels=clinvar_labels,
            global_ppdb_count=None if ppdb is None else int(ppdb),
            transcript=fields[transcript_idx],
            fields=tuple(fields),
        )


@dataclass(frozen=True)
class FilterConfig:
    """Thresholds for the filters.

    Attributes:
        max_removed_supporting_pct: Rows with supporting reads at or below
            this percentage are removed.
        max_removed_total_reads: Rows with total reads at or below this depth
            are removed.
        removed_labels: Variant labels that are removed.
        min_removed_ppdb_count: Rows with a global PPDB detection count at or
            above this are removed, unless the label or ClinVar protects them.
        protected_labels: Labels that are never removed by the PPDB filter.
        mane_select_only: Keep only rows on the transcript ClinVar marks as
            MANE Select, for variants where ClinVar names one.
    """

    max_removed_supporting_pct: float = 18.0
    max_removed_total_reads: int = 8
    min_removed_ppdb_count: int = 50
    protected_labels: frozenset[str] = frozenset(
        {VariantLabel.PATHOGENIC, VariantLabel.LIKELY_PATHOGENIC}
    )
    mane_select_only: bool = True
    removed_labels: frozenset[str] = frozenset(
        {
            VariantLabel.BENIGN,
            VariantLabel.LIKELY_BENIGN,
            VariantLabel.VUS_III,
            VariantLabel.VUS_IV,
            VariantLabel.VUS_V,
            VariantLabel.VUS_VI,
            VariantLabel.VUS_VII,
        }
    )


class VariantFilters:
    """Predicates that return ``True`` when a row should be removed."""

    @staticmethod
    def is_low_supporting_reads(row: VariantRow, config: FilterConfig) -> bool:
        """Check whether supporting reads are at or below the threshold.

        Args:
            row: The row to check.
            config: Filter thresholds.

        Returns:
            ``True`` if the row should be removed. Rows with unknown
            supporting reads are kept.
        """
        pct = row.supporting_reads_pct
        return pct is not None and pct <= config.max_removed_supporting_pct

    @staticmethod
    def is_low_total_reads(row: VariantRow, config: FilterConfig) -> bool:
        """Check whether total reads are at or below the threshold.

        Args:
            row: The row to check.
            config: Filter thresholds.

        Returns:
            ``True`` if the row should be removed. Rows with unknown depth
            are kept.
        """
        total = row.total_reads
        return total is not None and total <= config.max_removed_total_reads

    @staticmethod
    def is_removed_label(row: VariantRow, config: FilterConfig) -> bool:
        """Check whether the variant label is one of the removed labels.

        Args:
            row: The row to check.
            config: Filter thresholds.

        Returns:
            ``True`` if the row should be removed.
        """
        return row.variant_label in config.removed_labels

    @staticmethod
    def is_non_mane_transcript(row: VariantRow, config: FilterConfig) -> bool:
        """Check whether a known gene's row uses a non-MANE Select transcript.

        Uses ``MANE_SELECT_TRANSCRIPTS`` as the primary source. Genes not
        present in that map are left for ClinVar's fallback check in Stage 2.

        Args:
            row: The row to check.
            config: Filter thresholds.

        Returns:
            ``True`` if the row should be removed.
        """
        if not config.mane_select_only:
            return False
        expected = MANE_SELECT_TRANSCRIPTS.get(row.gene)
        return expected is not None and row.transcript.split(".")[0] != expected


RemovePredicate = Callable[[VariantRow], bool]


@dataclass
class FilterPipeline:
    """Applies filters in order and counts what each one removes.

    Attributes:
        config: Filter thresholds.
        removed_counts: Number of rows removed per filter name.
        kept_count: Number of rows kept.
    """

    config: FilterConfig
    removed_counts: Counter = field(default_factory=Counter)
    kept_count: int = 0

    def _filters(self) -> list[tuple[str, RemovePredicate]]:
        """Build the ordered list of named remove predicates.

        Returns:
            Pairs of filter name and predicate bound to the config.
        """
        config = self.config
        return [
            ("low_supporting_reads",
             lambda r: VariantFilters.is_low_supporting_reads(r, config)),
            ("low_total_reads",
             lambda r: VariantFilters.is_low_total_reads(r, config)),
            ("removed_label",
             lambda r: VariantFilters.is_removed_label(r, config)),
            ("non_mane_transcript",
             lambda r: VariantFilters.is_non_mane_transcript(r, config)),
        ]

    def keep(self, row: VariantRow) -> bool:
        """Decide whether a row passes every filter.

        Args:
            row: The row to evaluate.

        Returns:
            ``True`` if the row is kept. A removed row is counted against the
            first filter that removed it.
        """
        for name, should_remove in self._filters():
            if should_remove(row):
                self.removed_counts[name] += 1
                return False
        self.kept_count += 1
        return True

    @property
    def total_count(self) -> int:
        """Total number of rows evaluated (kept plus removed)."""
        return self.kept_count + sum(self.removed_counts.values())

    def record_removed(self, name: str, count: int) -> None:
        """Move rows from kept to removed for a filter applied after the others.

        Args:
            name: Filter name.
            count: Number of rows that were kept so far but are now removed.
        """
        if count:
            self.removed_counts[name] += count
            self.kept_count -= count

    def log_summary(self) -> None:
        """Log total rows, rows removed by each filter, and rows kept."""
        logger.info("Total rows: %d", self.total_count)
        for name, count in self.removed_counts.items():
            logger.info("Removed by %s: %d", name, count)
        logger.info("Total remaining rows in output: %d", self.kept_count)


class ClinvarLookupError(RuntimeError):
    """Raised when ClinVar cannot be queried after all retries."""


@dataclass(frozen=True)
class ClinvarConfig:
    """Settings for the ClinVar filter.

    Attributes:
        enabled: Whether to apply the filter.
        cache_path: SQLite file that remembers classifications between runs.
        use_csv_clinvar: When ``True``, use inline ClinVar labels from the
            CSV instead of querying the NCBI ClinVar API.
    """

    enabled: bool = True
    cache_path: Path = DEFAULT_CACHE
    use_csv_clinvar: bool = True


@dataclass(frozen=True)
class ClinvarInfo:
    """What ClinVar says about one RCV's variant.

    Attributes:
        classification: Germline classification, or ``NOT_FOUND`` if ClinVar
            has none.
        mane_transcripts: Unversioned accessions that ClinVar marks MANE
            Select for the variant. Empty if none is marked.
    """

    classification: str = NOT_FOUND
    mane_transcripts: tuple[str, ...] = ()


class ClinvarCache:
    """SQLite cache of ClinVar information, safe for parallel processes."""

    def __init__(self, path: Path) -> None:
        """Open or create the cache.

        Args:
            path: SQLite file. Parent directories are created.
        """
        path.parent.mkdir(parents=True, exist_ok=True)
        self._db = sqlite3.connect(path, timeout=60)
        self._db.execute(
            "CREATE TABLE IF NOT EXISTS clinvar_v2 ("
            "rcv TEXT PRIMARY KEY, classification TEXT NOT NULL, "
            "mane_select TEXT NOT NULL, fetched_at TEXT NOT NULL)"
        )
        self._db.commit()

    def get_many(self, rcvs: Iterable[str]) -> dict[str, ClinvarInfo]:
        """Return cached entries that are still fresh.

        Args:
            rcvs: RCV accessions to look up.

        Returns:
            Mapping from RCV to its information. Missing keys are not cached.
        """
        cutoff = (datetime.now(timezone.utc) - CACHE_MAX_AGE).isoformat()
        found: dict[str, ClinvarInfo] = {}
        for rcv in rcvs:
            row = self._db.execute(
                "SELECT classification, mane_select FROM clinvar_v2 "
                "WHERE rcv = ? AND fetched_at >= ?",
                (rcv, cutoff),
            ).fetchone()
            if row is not None:
                mane = tuple(row[1].split(",")) if row[1] else ()
                found[rcv] = ClinvarInfo(row[0], mane)
        return found

    def put_many(self, values: dict[str, ClinvarInfo]) -> None:
        """Store entries.

        Args:
            values: Mapping from RCV to its information.
        """
        now = datetime.now(timezone.utc).isoformat()
        self._db.executemany(
            "INSERT OR REPLACE INTO clinvar_v2 VALUES (?, ?, ?, ?)",
            [(rcv, i.classification, ",".join(i.mane_transcripts), now)
             for rcv, i in values.items()],
        )
        self._db.commit()

    def close(self) -> None:
        """Close the database."""
        self._db.close()


class ClinvarClient:
    """Fetches classifications and MANE Select transcripts from NCBI E-utilities."""

    def __init__(self) -> None:
        """Read the optional API key from the environment."""
        self._api_key = os.environ.get(API_KEY_ENV, "")
        self._interval = INTERVAL_WITH_KEY_S if self._api_key else INTERVAL_NO_KEY_S
        self._last_request = 0.0

    def _request(
        self, endpoint: str, params: dict[str, str], parse: Callable[[bytes], T]
    ) -> T:
        """Send one E-utilities request, pacing and retrying as needed.

        Args:
            endpoint: ``esearch.fcgi``, ``esummary.fcgi`` or ``efetch.fcgi``.
            params: Query parameters.
            parse: Converts the response body to the returned value.

        Returns:
            The parsed response.

        Raises:
            ClinvarLookupError: If every attempt fails.
        """
        params = {**params, "db": "clinvar", "tool": EUTILS_TOOL}
        if self._api_key:
            params["api_key"] = self._api_key
        data = urllib.parse.urlencode(params).encode()
        last_error: Exception = ClinvarLookupError("no attempt made")
        for attempt in range(MAX_ATTEMPTS):
            wait = self._interval - (time.monotonic() - self._last_request)
            if wait > 0:
                time.sleep(wait)
            self._last_request = time.monotonic()
            try:
                with urllib.request.urlopen(
                    f"{EUTILS_URL}/{endpoint}", data=data, timeout=REQUEST_TIMEOUT_S
                ) as response:
                    return parse(response.read())
            except (urllib.error.URLError, TimeoutError, json.JSONDecodeError,
                    ET.ParseError) as exc:
                last_error = exc
                logger.warning("ClinVar request failed (attempt %d/%d): %s",
                               attempt + 1, MAX_ATTEMPTS, exc)
                time.sleep(2 ** attempt)
        raise ClinvarLookupError(f"ClinVar lookup failed: {last_error}")

    def _search(self, rcvs: list[str]) -> list[str]:
        """Find the ClinVar record IDs for a batch of RCVs.

        Args:
            rcvs: RCV accessions.

        Returns:
            Record IDs. Several RCVs can share one record.
        """
        result = self._request(
            "esearch.fcgi",
            {"term": " OR ".join(rcvs), "retmax": str(len(rcvs)), "retmode": "json"},
            json.loads,
        )
        return result["esearchresult"]["idlist"]

    def _summarize(self, uids: list[str]) -> tuple[dict[str, str], dict[str, str]]:
        """Read classifications and RCV lists for a batch of record IDs.

        Args:
            uids: ClinVar record IDs.

        Returns:
            Mapping from RCV to record ID, and from record ID to the record's
            germline classification.
        """
        result = self._request(
            "esummary.fcgi", {"id": ",".join(uids), "retmode": "json"}, json.loads
        )["result"]
        rcv_to_uid: dict[str, str] = {}
        classification: dict[str, str] = {}
        for uid in result.get("uids", []):
            record = result[uid]
            description = record.get("germline_classification", {}).get("description", "")
            classification[uid] = description or NOT_FOUND
            for rcv in record.get("supporting_submissions", {}).get("rcv", []):
                rcv_to_uid[rcv] = uid
        return rcv_to_uid, classification

    @staticmethod
    def _parse_mane(body: bytes) -> dict[str, tuple[str, ...]]:
        """Read MANE Select accessions from a ClinVar variation XML response.

        Args:
            body: ``efetch`` response in VCV XML format.

        Returns:
            Mapping from record ID to unversioned MANE Select accessions.
        """
        found: dict[str, tuple[str, ...]] = {}
        for archive in ET.fromstring(body).iter("VariationArchive"):
            accessions = dict.fromkeys(
                e.get("sequenceAccession")
                for e in archive.iter("NucleotideExpression")
                if e.get("MANESelect") == "true" and e.get("sequenceAccession")
            )
            found[archive.get("VariationID", "")] = tuple(accessions)
        return found

    def _mane_select(self, uids: list[str]) -> dict[str, tuple[str, ...]]:
        """Fetch the MANE Select transcripts of a batch of records.

        Args:
            uids: ClinVar record IDs.

        Returns:
            Mapping from record ID to unversioned MANE Select accessions.
        """
        return self._request(
            "efetch.fcgi",
            {"id": ",".join(uids), "rettype": "vcv", "is_variationid": "true",
             "from_esearch": "true"},
            self._parse_mane,
        )

    def classify(self, rcvs: list[str]) -> dict[str, ClinvarInfo]:
        """Look up classifications and MANE Select transcripts in ClinVar.

        Args:
            rcvs: RCV accessions.

        Returns:
            Mapping from each RCV to its information. RCVs ClinVar does not
            know get an empty :class:`ClinvarInfo`.

        Raises:
            ClinvarLookupError: If ClinVar cannot be reached.
        """
        rcv_to_uid: dict[str, str] = {}
        classification: dict[str, str] = {}
        mane: dict[str, tuple[str, ...]] = {}
        for start in range(0, len(rcvs), SEARCH_BATCH):
            uids = self._search(rcvs[start:start + SEARCH_BATCH])
            for s_start in range(0, len(uids), SUMMARY_BATCH):
                part = uids[s_start:s_start + SUMMARY_BATCH]
                batch_rcv, batch_class = self._summarize(part)
                rcv_to_uid.update(batch_rcv)
                classification.update(batch_class)
            for f_start in range(0, len(uids), FETCH_BATCH):
                mane.update(self._mane_select(uids[f_start:f_start + FETCH_BATCH]))
        result: dict[str, ClinvarInfo] = {}
        for rcv in rcvs:
            uid = rcv_to_uid.get(rcv)
            result[rcv] = ClinvarInfo() if uid is None else ClinvarInfo(
                classification.get(uid, NOT_FOUND), mane.get(uid, ()))
        return result


class ClinvarStage:
    """Filters that need ClinVar classifications, applied after the row filters.

    Two filters run here:
    - ``clinvar_benign``: drop a variant when all of its ClinVar
      classifications are Benign, Likely benign, Benign/Likely benign, or
      Uncertain significance.
    - ``high_ppdb_not_pathogenic``: drop a variant seen at least
      ``min_removed_ppdb_count`` times in the global PPDB when its label is not
      Pathogenic or LikelyPathogenic and ClinVar does not say Uncertain
      significance, Pathogenic or Likely pathogenic.

    - ``non_mane_transcript``: for genes not listed in
      ``MANE_SELECT_TRANSCRIPTS``, when ClinVar marks a MANE Select transcript
      for the variant, drop rows on any other transcript.

    Rows that ClinVar does not classify (no RCV, or RCVs not found) are not
    touched by the first two filters. Rows whose variant has no MANE Select
    transcript in ClinVar are not touched by the third.
    """

    BENIGN_FILTER_NAME = "clinvar_benign"
    PPDB_FILTER_NAME = "high_ppdb_not_pathogenic"
    MANE_FILTER_NAME = "non_mane_transcript"
    _BENIGN = frozenset(str(c) for c in ClinvarClassification)
    _SUPPORT = frozenset(str(c) for c in ClinvarSupportClassification)

    def __init__(self, cache: ClinvarCache, client: ClinvarClient,
                 config: FilterConfig) -> None:
        """Create the stage.

        Args:
            cache: Local classification cache.
            client: ClinVar client used for cache misses.
            config: Filter thresholds.
        """
        self._cache = cache
        self._client = client
        self._config = config

    def _infos(self, rows: list[VariantRow]) -> dict[str, ClinvarInfo]:
        """Get ClinVar information for every RCV in the rows.

        Args:
            rows: Rows whose RCVs are needed.

        Returns:
            Mapping from RCV to its classification and MANE Select transcripts.

        Raises:
            ClinvarLookupError: If ClinVar cannot be reached.
        """
        wanted = list(dict.fromkeys(r for row in rows for r in row.rcv_ids))
        known = self._cache.get_many(wanted)
        missing = [rcv for rcv in wanted if rcv not in known]
        logger.info("ClinVar: %d RCV ids, %d cached, %d to fetch",
                    len(wanted), len(known), len(missing))
        if missing:
            fetched = self._client.classify(missing)
            self._cache.put_many(fetched)
            known.update(fetched)
        return known

    @classmethod
    def _evaluate(
        cls,
        row: VariantRow,
        found: set[str],
        mane: set[str],
        config: FilterConfig,
    ) -> Optional[str]:
        """Decide which Stage-2 filter, if any, removes a row.

        Args:
            row: The row to check.
            found: ClinVar classifications associated with the row.
            mane: Unversioned MANE Select transcripts from ClinVar.
            config: Filter thresholds.

        Returns:
            The filter name, or ``None`` if the row is kept.
        """
        if found and found <= cls._BENIGN:
            return cls.BENIGN_FILTER_NAME
        count = row.global_ppdb_count
        if (found and count is not None
                and count >= config.min_removed_ppdb_count
                and row.variant_label not in config.protected_labels
                and not found & cls._SUPPORT):
            return cls.PPDB_FILTER_NAME
        if (config.mane_select_only
                and row.gene not in MANE_SELECT_TRANSCRIPTS
                and mane
                and row.transcript.split(".")[0] not in mane):
            return cls.MANE_FILTER_NAME
        return None

    def _reason(self, row: VariantRow, infos: dict[str, ClinvarInfo]) -> Optional[str]:
        """Decide which filter, if any, removes a row using API metadata.

        Args:
            row: The row to check.
            infos: ClinVar information for each RCV.

        Returns:
            The filter name, or ``None`` if the row is kept.
        """
        known = [infos[r] for r in row.rcv_ids if r in infos]
        found = {i.classification for i in known if i.classification}
        mane = {t for i in known for t in i.mane_transcripts}
        return self._evaluate(row, found, mane, self._config)

    @classmethod
    def apply_csv(
        cls, rows: list[VariantRow], config: FilterConfig
    ) -> tuple[list[VariantRow], Counter]:
        """Apply Stage-2 filters using inline ClinVar labels from the CSV.

        Makes no API calls and does not touch the SQLite cache. Because the
        CSV has no ClinVar MANE Select metadata, only the benign and PPDB
        filters run here (the 152-gene ``MANE_SELECT_TRANSCRIPTS`` filter still
        runs in Stage 1).

        Args:
            rows: Rows that passed Stage 1.
            config: Filter thresholds.

        Returns:
            The rows to keep, and the number removed by each filter.
        """
        kept: list[VariantRow] = []
        removed: Counter = Counter()
        for row in rows:
            reason = cls._evaluate(row, set(row.clinvar_labels), set(), config)
            if reason is None:
                kept.append(row)
            else:
                removed[reason] += 1
        return kept, removed

    def reasons(self, rows: list[VariantRow]) -> list[Optional[str]]:
        """Find the removing filter for each row.

        Args:
            rows: Rows that passed the other filters.

        Returns:
            One entry per row: the filter name, or ``None`` if kept.

        Raises:
            ClinvarLookupError: If ClinVar cannot be reached.
        """
        infos = self._infos(rows)
        return [self._reason(row, infos) for row in rows]

    def apply(self, rows: list[VariantRow]) -> tuple[list[VariantRow], Counter]:
        """Remove rows rejected by the ClinVar-dependent filters.

        A row with no RCV, or whose RCVs ClinVar cannot classify, is always
        kept by the benign and PPDB filters. A row is kept by the MANE filter
        when ClinVar names no MANE Select transcript for its variant.

        Args:
            rows: Rows that passed the other filters.

        Returns:
            The rows to keep, and the number removed by each filter.

        Raises:
            ClinvarLookupError: If ClinVar cannot be reached.
        """
        kept: list[VariantRow] = []
        removed: Counter = Counter()
        for row, reason in zip(rows, self.reasons(rows)):
            if reason is None:
                kept.append(row)
            else:
                removed[reason] += 1
        return kept, removed


class VariantCsv:
    """Streaming reader and writer for tab-delimited case exports."""

    @staticmethod
    def _find_suffix_index(header: list[str], suffix: str) -> int:
        """Find the single column whose name ends with ``suffix``.

        Args:
            header: Column names.
            suffix: Required column name ending.

        Returns:
            The column index.

        Raises:
            ValueError: If zero or several columns match.
        """
        matches = [i for i, name in enumerate(header) if name.endswith(suffix)]
        if len(matches) != 1:
            raise ValueError(
                f"Expected one column ending with {suffix!r}, "
                f"found {len(matches)}"
            )
        return matches[0]

    @staticmethod
    def read_header(path: Path) -> list[str]:
        """Read the header line of a case export.

        Args:
            path: Input file.

        Returns:
            The column names.

        Raises:
            ValueError: If the file is empty.
        """
        with path.open(newline="") as handle:
            header = next(csv.reader(handle, delimiter=DELIMITER), None)
        if header is None:
            raise ValueError(f"{path} is empty")
        return header

    @staticmethod
    def read_rows(path: Path, header: list[str]) -> Iterator[VariantRow]:
        """Yield typed rows from a case export, skipping the header.

        Args:
            path: Input file.
            header: Column names, from :meth:`read_header`.

        Yields:
            One :class:`VariantRow` per data line.

        Raises:
            ValueError: If a required column is missing or ambiguous, a line
                has the wrong number of columns, or a read value is not
                numeric.
        """
        gene_idx = header.index(Column.GENE)
        label_idx = header.index(Column.VARIANT_LABEL)
        supporting_idx = VariantCsv._find_suffix_index(
            header, Column.SUPPORTING_READS_SUFFIX
        )
        total_idx = VariantCsv._find_suffix_index(
            header, Column.TOTAL_READS_SUFFIX
        )
        clinvar_idx = header.index(Column.CLINVAR)
        ppdb_idx = header.index(Column.GLOBAL_PPDB_COUNT)
        transcript_idx = header.index(Column.TRANSCRIPT)
        with path.open(newline="") as handle:
            reader = csv.reader(handle, delimiter=DELIMITER)
            next(reader)
            for fields in reader:
                if len(fields) != len(header):
                    raise ValueError(
                        f"Line {reader.line_num}: expected {len(header)} "
                        f"columns, found {len(fields)}"
                    )
                yield VariantRow.from_fields(
                    fields, gene_idx, label_idx, supporting_idx, total_idx,
                    clinvar_idx, ppdb_idx, transcript_idx,
                )

    @staticmethod
    def write(path: Path, header: list[str], rows: Iterable[VariantRow]) -> None:
        """Write the header and rows to a tab-delimited file.

        Args:
            path: Output file.
            header: Column names.
            rows: Rows to write, with their original values.
        """
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter=DELIMITER, lineterminator="\n")
            writer.writerow(header)
            for row in rows:
                writer.writerow(row.fields)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments.

    Args:
        argv: Argument list, or ``None`` to use ``sys.argv``.

    Returns:
        The parsed arguments.
    """
    defaults = FilterConfig()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", type=Path, required=True,
                        help="Case export file.")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="Filtered output file.")
    parser.add_argument("--max-removed-supporting-pct", type=float,
                        default=defaults.max_removed_supporting_pct,
                        help="Remove rows with supporting reads <= this percent.")
    parser.add_argument("--max-removed-total-reads", type=int,
                        default=defaults.max_removed_total_reads,
                        help="Remove rows with total reads <= this depth.")
    parser.add_argument("--min-removed-ppdb-count", type=int,
                        default=defaults.min_removed_ppdb_count,
                        help="Remove rows with global PPDB detection count >= this "
                             "unless Pathogenic/LikelyPathogenic or supported by ClinVar. "
                             "Rows ClinVar does not classify are kept.")
    parser.add_argument("--keep-all-transcripts", action="store_true",
                        help="Do not restrict rows to ClinVar's MANE Select transcript.")
    parser.add_argument("--skip-clinvar", action="store_true",
                        help="Do not query ClinVar; also disables the PPDB filter "
                             "and ClinVar MANE fallback (works offline).")
    parser.add_argument("--clinvar-cache", type=Path, default=DEFAULT_CACHE,
                        help="SQLite file caching ClinVar classifications.")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the filter.

    Args:
        argv: Argument list, or ``None`` to use ``sys.argv``.

    Returns:
        Process exit code.

    Raises:
        FileExistsError: If the output path is the same as the input path.
    """
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    if args.output.resolve() == args.input.resolve():
        raise FileExistsError("Output path must differ from the input path")

    config = FilterConfig(
        max_removed_supporting_pct=args.max_removed_supporting_pct,
        max_removed_total_reads=args.max_removed_total_reads,
        min_removed_ppdb_count=args.min_removed_ppdb_count,
        mane_select_only=not args.keep_all_transcripts,
    )
    pipeline = FilterPipeline(config)
    header = VariantCsv.read_header(args.input)
    kept = [row for row in VariantCsv.read_rows(args.input, header)
            if pipeline.keep(row)]
    clinvar = ClinvarConfig(enabled=not args.skip_clinvar,
                            cache_path=args.clinvar_cache)
    if not clinvar.enabled:
        logger.warning("ClinVar filters skipped: clinvar_benign, "
                       "high_ppdb_not_pathogenic and ClinVar fallback for "
                       "non_mane_transcript are not applied")
    elif clinvar.use_csv_clinvar:
        logger.info("Using inline CSV ClinVar labels (no API calls)")
        kept, removed = ClinvarStage.apply_csv(kept, config)
        for name, count in removed.items():
            pipeline.record_removed(name, count)
    else:
        cache = ClinvarCache(clinvar.cache_path)
        try:
            kept, removed = ClinvarStage(cache, ClinvarClient(), config).apply(kept)
        finally:
            cache.close()
        for name, count in removed.items():
            pipeline.record_removed(name, count)
    VariantCsv.write(args.output, header, kept)
    pipeline.log_summary()
    logger.info("Wrote %s", args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
