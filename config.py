"""
Auto-Report Configuration: color maps, paths, rendering parameters.
"""
import os

# ── Project root ──────────────────────────────────────────────
ROOT = os.path.dirname(os.path.abspath(__file__))
EXAMPLE = os.path.join(ROOT, "example")
STATIC_DIR = os.path.join(ROOT, "templates", "static")

# ── PyMOL rendering defaults ─────────────────────────────────
RENDER_WIDTH = 1200
RENDER_HEIGHT = 1200
RENDER_DPI = 300

# ── Color schemes for PyMOL ──────────────────────────────────

# pLDDT coloring (AlphaFold-style)
PLDDT_COLORS = [
    ("blue",   "b > 90"),
    ("cyan",   "b < 90 and b > 70"),
    ("yellow", "b < 70 and b > 50"),
    ("orange", "b < 50"),
]

# GPSite binding score gradient (gray → red)
GPSITE_SPECTRUM = "gray90 lightpink salmon red"
GPSITE_THRESHOLDS = [
    ("gray90",    "b < 25"),
    ("lightpink", "b > 25 and b < 50"),
    ("salmon",    "b > 50 and b < 75"),
    ("red",       "b > 75"),
]

# Hotspot coloring (yellow → orange → red)
HOTSPOT_SPECTRUM = "yellow orange red"

# Chain colors for complexes
CHAIN_COLORS = {
    "target":   "gray70",
    "binder":   "marine",
    "nanobody": "forest",
}

# Domain highlight color
DOMAIN_COLOR = "wheat"

# ── View directions ──────────────────────────────────────────
VIEW_DIRECTIONS = {
    "front": [],
    "back":  ["turn y, 180"],
    "left":  ["turn y, -90"],
    "top":   ["turn x, -90"],
}

# ── Path helpers ─────────────────────────────────────────────
def protein_dir(protein_id):
    return os.path.join(EXAMPLE, protein_id)

def output_dir(protein_id):
    d = os.path.join(ROOT, "output", protein_id)
    os.makedirs(d, exist_ok=True)
    return d

def images_dir(protein_id):
    d = os.path.join(output_dir(protein_id), "images")
    os.makedirs(d, exist_ok=True)
    return d


def data_dir(protein_id):
    d = os.path.join(output_dir(protein_id), "data")
    os.makedirs(d, exist_ok=True)
    return d
