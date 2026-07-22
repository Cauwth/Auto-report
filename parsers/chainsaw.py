"""
Parser for Chainsaw domain prediction output.
Input: zmga20ox5_chainsaw.tsv
"""
import csv
import os


def parse_chainsaw(tsv_path: str) -> dict:
    """
    Parse Chainsaw TSV file.
    Returns dict with domain prediction info.
    """
    if not os.path.exists(tsv_path):
        raise FileNotFoundError(f"Chainsaw TSV not found: {tsv_path}")

    with open(tsv_path, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        row = next(reader)

    chopping = row.get("chopping", "")
    parts = chopping.split("-") if chopping else ["", ""]

    return {
        "protein_id": row.get("chain_id", ""),
        "nres": int(row.get("nres", 0)),
        "ndom": int(row.get("ndom", 0)),
        "domain": {
            "start": int(parts[0]) if len(parts) == 2 else None,
            "end": int(parts[1]) if len(parts) == 2 else None,
            "chopping": chopping,
        },
        "confidence": float(row.get("confidence", 0)),
        "time_sec": float(row.get("time_sec", 0)),
    }
