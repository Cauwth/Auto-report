"""
Parser for MVGNN hotspot prediction output.
Input: zmga20ox5-MVGNN-score.csv
"""
import csv
import os
import re


def parse_mvpgnn(csv_path: str) -> dict:
    """
    Parse MVGNN score CSV.
    Returns hotspot predictions sorted by score.
    """
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"MVGNN CSV not found: {csv_path}")

    with open(csv_path, "r") as fh:
        reader = csv.DictReader(fh)
        row = next(reader)

    protein_id = row.get("ID", "")
    hotspots_raw = row.get("hotspots", "")

    # Parse "S44(0.3612), I45(0.3501), ..." format
    hotspots = []
    for match in re.finditer(r"([A-Z])(\d+)\(([\d.]+)\)", hotspots_raw):
        hotspots.append({
            "residue": f"{match.group(1)}{match.group(2)}",
            "aa": match.group(1),
            "position": int(match.group(2)),
            "score": float(match.group(3)),
        })

    # Already sorted by score in source, but ensure
    hotspots.sort(key=lambda x: x["score"], reverse=True)

    # Build residue score map
    residue_scores = {h["position"]: h["score"] for h in hotspots}

    # Summary stats
    scores = [h["score"] for h in hotspots]
    return {
        "protein_id": protein_id,
        "n_residues": len(hotspots),
        "top_20": hotspots[:20],
        "top_10": hotspots[:10],
        "hotspots": hotspots,
        "residue_scores": residue_scores,
        "mean_score": sum(scores) / len(scores) if scores else 0,
        "max_score": max(scores) if scores else 0,
        "min_score": min(scores) if scores else 0,
    }
