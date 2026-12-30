# MyOme Automation

Utility for filtering Myome case export files and writing the retained variant rows to a tab-delimited output file.

## Requirements

- **Python 3.11+** (uses `enum.StrEnum`; standard library only, no third-party packages required)
- Optional: set `NCBI_API_KEY` in the environment if using the NCBI E-utilities API mode for higher rate limits.

## Usage

```bash
python filter_variants.py -i INPUT.csv -o OUTPUT.tsv
```

### Options

| Flag | Default | Description |
| --- | --- | --- |
| `-i`, `--input` | *(required)* | Input case export file (tab-delimited). |
| `-o`, `--output` | *(required)* | Output path for filtered rows (must differ from input). |
| `--max-removed-supporting-pct` | `18.0` | Remove rows with supporting reads `<=` this percentage. |
| `--max-removed-total-reads` | `8` | Remove rows with total reads `<=` this depth. |
| `--min-removed-ppdb-count` | `50` | Remove rows with global PPDB detection count `>=` this value unless protected by label (`Pathogenic` / `LikelyPathogenic`) or ClinVar. |
| `--keep-all-transcripts` | off | Do not restrict rows to MANE Select transcripts. |
| `--skip-clinvar` | off | Skip ClinVar checks (also disables PPDB filtering and ClinVar MANE fallback; works offline). |
| `--clinvar-cache` | `../clinvar_cache.sqlite3` | Path to SQLite cache for ClinVar classifications (pass this flag if you want the cache inside the repo directory). |

## Notes

- By default, `ClinvarConfig.use_csv_clinvar` is `True`, so the script reads inline ClinVar labels from the input file without making API calls.
- Input CSVs, filtered TSV outputs, and local SQLite cache files are excluded via `.gitignore`.
