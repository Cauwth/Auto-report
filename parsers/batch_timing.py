"""
Parse batch_test.log for precise wall-clock and half-completion timing.
"""
import os
import re
from datetime import datetime


def parse_batch_timing(log_path: str, protein_label: str) -> dict:
    """
    Extract wall-clock and half-binder timing from a batch_test.log.

    The log contains multiple proteins; we isolate the section matching
    `protein_label` (e.g., 'zmga20ox5_40toend' or 'zmga20ox5_100toend').

    Returns dict with: wall_clock_h, half_binders_h, total_binders, n_gpus_passed.
    Returns empty dict if log not found or protein not in log.
    """
    if not os.path.exists(log_path):
        return {}

    with open(log_path, "r") as fh:
        lines = fh.readlines()

    # Find the protein section: look for the section header line
    # Format varies: "zmga20ox5_40toend — launching 8 parallel..." or
    #                "[1/4] zmga20ox5_100toend — 8 parallel GPU jobs"
    section_start = None
    for i, line in enumerate(lines):
        if protein_label in line and ("launching" in line or "parallel GPU" in line):
            section_start = i
            break

    if section_start is None:
        return {}

    # Find the "Done" line to bound the section end
    section_end = None
    for i in range(section_start, len(lines)):
        if protein_label in lines[i] and "Done:" in lines[i] and "GPUs passed" in lines[i]:
            section_end = i
            break

    if section_end is None:
        return {}

    # Parse launch time from the first launch line in the section
    launch_dt = None
    for i in range(section_start, section_end + 1):
        m = re.match(r"\[(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\]\s+GPU\s+(\d+):\s+launched", lines[i])
        if m:
            dt = datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")
            if launch_dt is None or dt < launch_dt:
                launch_dt = dt

    if launch_dt is None:
        return {}

    # Parse per-GPU PASS lines
    gpu_times = []  # (gpu_id, completion_dt, binders)
    for i in range(section_start, section_end + 1):
        m = re.match(
            r"\[(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\]\s+GPU\s+(\d+):\s+PASS\s+\|\s+[\d.]+\w\s+\|\s+rounds=\d+\s+\|\s+binders=(\d+)",
            lines[i]
        )
        if m:
            dt = datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")
            gpu_id = int(m.group(2))
            n_binders = int(m.group(3))
            gpu_times.append((gpu_id, dt, n_binders))

    if not gpu_times:
        return {}

    # Sort by completion time
    gpu_times.sort(key=lambda x: x[1])

    # Wall clock = last GPU - launch
    wall_clock_h = (gpu_times[-1][1] - launch_dt).total_seconds() / 3600

    # Half-binder time: accumulate binders from fastest GPUs until >= half total
    total_binders = sum(g[2] for g in gpu_times)
    half_target = total_binders / 2
    accumulated = 0
    half_binders_h = wall_clock_h
    for gpu_id, dt, nb in gpu_times:
        accumulated += nb
        if accumulated >= half_target:
            half_binders_h = (dt - launch_dt).total_seconds() / 3600
            break

    # Parse Done line for total summary
    n_gpus_passed = len(gpu_times)

    return {
        "wall_clock_h": round(wall_clock_h, 2),
        "half_binders_h": round(half_binders_h, 2),
        "total_binders": total_binders,
        "n_gpus_passed": n_gpus_passed,
    }
