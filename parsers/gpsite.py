"""
Parser for GPSite binding site prediction output.
Inputs: overview.txt + zmga20ox5.txt (per-residue) + test_seq.fa
"""
import csv
import os


def parse_gpsite(pred_dir: str) -> dict:
    """
    Parse GPSite prediction directory.
    Returns overview metrics and per-residue binding scores.
    """
    overview_path = os.path.join(pred_dir, "overview.txt")

    # Find per-residue file (not overview.txt, named after protein)
    import glob as _glob
    per_res_candidates = [p for p in _glob.glob(os.path.join(pred_dir, "*.txt"))
                          if os.path.basename(p) != "overview.txt"]
    if not per_res_candidates:
        raise FileNotFoundError(f"No per-residue file found in: {pred_dir}")
    per_res_path = per_res_candidates[0]

    if not os.path.exists(overview_path):
        raise FileNotFoundError(f"GPSite overview not found: {overview_path}")

    # Parse overview
    with open(overview_path, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        overview = next(reader)

    binding_types = [
        "DNA_Binding", "RNA_Binding", "Peptide_Binding", "Protein_Binding",
        "ATP_Binding", "HEM_Binding", "ZN_Binding", "CA_Binding",
        "MG_Binding", "MN_Binding",
    ]

    binding_scores = {}
    for bt in binding_types:
        key = bt.replace("_Binding", "")
        binding_scores[key] = float(overview.get(bt, 0))

    # Parse per-residue scores
    # Note: per-residue file uses lowercase "_binding" but overview uses "_Binding"
    per_residue = []
    with open(per_res_path, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        # Build a mapping from actual file headers to short names
        raw_headers = reader.fieldnames or []
        header_map = {}  # raw_header → short_name (e.g. DNA)
        for h in raw_headers:
            h_lower = h.lower()
            for bt in binding_types:
                if h_lower == bt.lower():
                    header_map[h] = bt.replace("_Binding", "")

        for row in reader:
            entry = {
                "position": int(row["No."]),
                "aa": row["AA"],
            }
            for raw_h, short_key in header_map.items():
                val = row.get(raw_h, "0")
                entry[short_key] = float(val) if val else 0.0
            per_residue.append(entry)

    # Top residues per binding type
    top_residues = {}
    for bt_key in binding_scores:
        sorted_res = sorted(per_residue, key=lambda r, k=bt_key: r[k], reverse=True)
        top_residues[bt_key] = [
            {"position": r["position"], "aa": r["aa"], "score": r[bt_key]}
            for r in sorted_res[:5] if r[bt_key] > 0.01
        ]

    # Rank binding types
    ranked = sorted(binding_scores.items(), key=lambda x: x[1], reverse=True)

    return {
        "protein_id": overview.get("ID", ""),
        "length": int(overview.get("Length", 0)),
        "plddt": float(overview.get("pLDDT", 0)),
        "ptm": float(overview.get("pTM", 0)),
        "binding_scores": binding_scores,
        "binding_ranked": ranked,
        "top_bindings": ranked[:4],
        "per_residue": per_residue,
        "top_residues": top_residues,
        "binding_types": [bt.replace("_Binding", "") for bt in binding_types],
    }
