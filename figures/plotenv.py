"""Shared rendering paths and font resolution. Set by render.py."""
from functools import lru_cache
from pathlib import Path
import os

def plot_data():
    return Path(os.environ["DOF_FIGURE_DATA"])

def plot_output():
    return Path(os.environ["DOF_FIGURE_OUT"])

@lru_cache(maxsize=1)
def plot_font():
    from matplotlib import font_manager as fm
    directory = os.environ.get("DOF_FONT_DIR")
    if directory:
        files = sorted(Path(directory).glob("*.ttf"))
        if not files:
            raise ValueError("The requested font directory contains no .ttf files")
        for font in files:
            fm.fontManager.addfont(str(font))
    requested = os.environ.get("DOF_FONT")
    for name in ([requested] if requested else ["Arial", "DejaVu Sans"]):
        try:
            fm.findfont(fm.FontProperties(family=[name]), fallback_to_default=False)
            return name
        except ValueError:
            continue
    raise ValueError(f"Font family is unavailable: {requested}")

def register_faces(directory, aliases):
    from matplotlib import font_manager as fm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    if directory:
        os.environ["DOF_FONT_DIR"] = str(directory)
        plot_font.cache_clear()
    family = plot_font()
    for alias, weight, style in zip(aliases, ("normal","bold","normal","bold"), ("normal","normal","italic","italic"), strict=True):
        properties = fm.FontProperties(family=[family], weight=weight, style=style)
        pdfmetrics.registerFont(TTFont(alias, fm.findfont(properties, fallback_to_default=False)))

