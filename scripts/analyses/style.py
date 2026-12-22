#!/usr/bin/env python3
"""Shared colours for scripts/analyses/* (generic palette, no sample data).

Legacy names (CAMPO/MOZO/SUB_A_COLOR) map to the first palette entries so
older scripts keep working; new scripts should use color_for_pop(pop, idx).
"""
import matplotlib

matplotlib.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

PALETTE = ["#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#999999"]


def color_for_pop(population: str, index: int = 0) -> str:
    return PALETTE[index % len(PALETTE)]


# Legacy aliases (palette positions 0/1 and subgroup shades)
CAMPO = PALETTE[0]
MOZO = PALETTE[1]
FIELD_COLOR = PALETTE[0]
LAB_COLOR = PALETTE[1]
SUB_A_COLOR = PALETTE[5]
SUB_B_COLOR = PALETTE[2]

MM = 1 / 25.4  # mm to inches (legacy figure sizing in analyses scripts)
