"""Shared Nature journal styling and matte semantic palette for all figures.

Edit colors, fonts, or sizes here and every figure in the project updates together.
Compatible with Fignimble (pachterlab/Fignimble) CLI and macOS visual editor.
"""
from pathlib import Path
from fignimble import Labels, Style

FIG_DIR = Path(__file__).resolve().parent
DATA_DIR = FIG_DIR.parent.parent / "data"

# Okabe-Ito base palette + Deep Red (#A50F15) primary accent
PAL = {
    "frame0": "#338EC1",       # Okabe-Ito Blue-derived mid-tone: Frame-0 C5-MTase core
    "frame0_dk": "#005382",    # Dark Blue: conserved Frame-0 motifs (I, VI, VIII, X)
    "frame0_lt": "#EDF5FA",    # Light Blue tint
    "plus1": "#A50F15",        # Deep Red primary accent: +1 CSLSDILE/KYFLS gene/domain (Arch 1)
    "plus1_lt": "#F8ECEC",     # Light Deep Red tint
    "motif9": "#009E73",       # Okabe-Ito Bluish Green: Conserved Motif IX (and R1 lock residue)
    "motif9_lt": "#E7F6F2",    # Light Bluish Green tint
    "motif4": "#E69F00",       # Okabe-Ito Orange: Conserved Motif IV (PCQ catalytic Cys)
    "motif4_lt": "#FDF6E8",    # Light Orange tint
    "arch2": "#CC79A7",        # Okabe-Ito Reddish Purple: Derived Arch 2 split-Motif-IX
    "arch2_lt": "#FBF5F8",     # Light Reddish Purple tint
    "arch3": "#0072B2",        # Okabe-Ito Blue: Derived Arch 3 in-frame C-terminal fusion
    "arch3_lt": "#EDF5FA",     # Light Blue tint
    "ctrl": "#AEB8C0",         # Neutral gray (structural elements / background controls ONLY)
    "ctrl_lt": "#EDF0F3",      # Subtle neutral fill
    "dna": "#8B959E",          # Neutral structural gray for DNA duplex
    "dna_lt": "#D6DDE3",       # Subtle DNA rung gray
    "ink": "#000000",          # Pure black ink for all text and borders
    "muted": "#000000",        # Failsafe: never emit gray text
    "rule": "#AEB8C0",         # Structural dashed/dotted reference lines
    "grid": "#D6DDE3",         # Subtle axis gridline
    "bg_box": "#FFFFFF",       # Pure white panel inset fill
}

STYLE = Style.journal(
    "nature",
    font="Helvetica",
    size=7.0,
    linewidth=0.65,
    labels=Labels.journal("nature", case="upper"),
    palette=[
        PAL["frame0"],
        PAL["plus1"],
        PAL["motif9"],
        PAL["arch3"],
        PAL["arch2"],
        PAL["motif4"],
        PAL["ctrl"],
    ],
    despine=True,
    rc={
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial"],
        "font.monospace": ["Menlo", "DejaVu Sans Mono"],
        "mathtext.fontset": "cm",
        "text.hinting": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "axes.edgecolor": "#000000",
    },
)
