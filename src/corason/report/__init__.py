"""Rendering the result: JSON, tables, GenBank, and the HTML report.

``corason.json`` is the centre. Every other artifact is generated from
:class:`~corason.report.result.CorasonResult`, so the CLI and a future web frontend
render the same structure.
"""

from __future__ import annotations

from .colors import fill_for, opacity_for, stroke_for
from .genbank import cluster_record, write_genbank
from .html import render, write_html
from .layout import Figure, build_figure
from .result import CorasonResult, build_result
from .svg import render_svg, write_svg
from .writer import write_outputs

__all__ = [
    "CorasonResult",
    "Figure",
    "build_figure",
    "build_result",
    "cluster_record",
    "fill_for",
    "opacity_for",
    "render",
    "render_svg",
    "stroke_for",
    "write_genbank",
    "write_html",
    "write_outputs",
    "write_svg",
]
