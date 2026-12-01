"""Shared algorithm names, plotting styles, and legend order."""

from matplotlib.path import Path

AM = "CLUSTERFUCKS-AM"
AM_BIO = "CLUSTERFUCKS-AM-bio"
LEGACY_AM_BIO = "CLUSTERFUCKS-AM (bio)"
HOPPER_GONZALEZ = "Hopper / Gonzalez"
PLANAR_COMPARISON_METHODS = (AM, AM_BIO, "CLUSTERFUCKS-W", "CLUSTERFUCKS-L", "centroid", "hopper")

TREE_MARKER = Path([
    (0, 1),
    (0.8, -0.5),
    (0.18, -0.5),
    (0.18, -1),
    (-0.18, -1),
    (-0.18, -0.5),
    (-0.8, -0.5),
    (0, 1),
])

def canonical_name(name):
    return AM_BIO if name == LEGACY_AM_BIO else name


# Insertion order is the legend order. Extensions stay beside their base method.
_STYLES = {
    # Our algorithms
    "CLUSTERFUCKS-L": ("#D99B00", "^", "-"),
    "CLUSTERFUCKS-M": ("#BB751C", "^", "--"),
    AM: ("#D33682", "^", "-"),
    AM_BIO: ("#8052E3", "^", "-."),
    "Zero-offset AM": ("#E58DB4", "^", "--"),
    "CLUSTERFUCKS-W": ("#008E66", "^", "-"),
    "CLUSTERFUCKS-W11": ("#E66C00", "^", ":"),
    # "CLUSTERFUCKS-W-best4": ("#00845F", "^", "--"),
    "CLUSTERFUCKS-W-best4": ("#60C4A5", "^", "--"),

    "centroid": ("#0072B2", "s", "-"),
    # "centroid-best4": ("#0072B2", "s", "--"),
    "centroid-best4": ("#56B4E9", "s", "--"),

    # Baselines
    "Hopper": ("#252525", "o", "-"),
    "Treehopper": ("#6A8B10", TREE_MARKER, ":"),
    "Gonzalez": ("#252525", "o", "--"),
    "scValue": ("#A65353", "p", "-"),
    "GeoSketch": ("#795548", "D", "-."),
    "Max Coverage": ("#66849B", "X", "-"),
    "Uniform": ("#AAAAAA", "o", ":"),
    "Random": ("#656565", "v", "--"),
    "Sampled 20": ("#526E92", "h", "-."),
    "Full-training 1-NN": ("#333333", "*", "--"),
}
# Extra variants need distinct shades when plotted beside their base methods.
_VARIANT_COLORS = {
    "CLUSTERFUCKS-L-grid": "#AC7400",
    "CLUSTERFUCKS-M-p": "#9B4F20",
    "CLUSTERFUCKS-W+LS": "#319478",
    "CLUSTERFUCKS-W-best4+LS": "#00543D",
    "CLUSTERFUCKS-W-tree": "#279D83",
    "CLUSTERFUCKS-W (K=31 λ=8)": "#3AA78C",
    "centroid+LS": "#278FBF",
    "centroid-best4+LS": "#004D80",
    "centroid-tree": "#3399C7",
    "centroid-strip": "#36718C",
    "centroid-auto": "#1F536A",
    "CLUSTERFUCKS-L-strip": "#E5AC38",
    "centroid-g1": "#80C7EF",
    "centroid-g2": "#3198D0",
    "Hopper-best4": "#515151",
    "Gonzalez-grid": "#666666",
    "Gonzalez-scan": "#A0A0A0",
    "Treehopper32": "#6B6410",
    "Max Coverage-any": "#9498B8",
}
_HOLLOW = {"Gonzalez", "GeoSketch", "Uniform"}
_ORDER = {name: rank for rank, name in enumerate(_STYLES)}
_ALIASES = {
    "hopper": "Hopper", "treehopper": "Treehopper", "farthest": "Gonzalez",
    "Farthest First": "Gonzalez", "maxcov": "Max Coverage", "random": "Random",
    "uniform-sample": "Uniform", "sampled20": "Sampled 20",
    "CLUSTERFUCKS-AM (zero offset)": "Zero-offset AM",
    "all-train-1nn": "Full-training 1-NN",
}
_VARIANT_NAMES = {
    "hopper-best4": "Hopper-best4", "treehopper32": "Treehopper32",
    "farthest-grid": "Gonzalez-grid", "farthest-scan": "Gonzalez-scan",
    "maxcov-any": "Max Coverage-any",
}


def display_name(name):
    name = canonical_name(name)
    return _ALIASES.get(name, _VARIANT_NAMES.get(name, name))


def _base(name):
    name = display_name(name).replace("-pc", "")
    if name == "CLUSTERFUCKS-W (K=11 λ=8)":
        return "CLUSTERFUCKS-W11"
    for base in sorted(_STYLES, key=len, reverse=True):
        if name == base or name.startswith((base + "-", base + "+", base + " ")):
            return base
    if name in (HOPPER_GONZALEZ, "Hopper (= 1.0)"):
        return "Hopper"
    if name == "Treehopper32":
        return "Treehopper"
    return name


def style(name):
    base = _base(name)
    color, marker, line = _STYLES[base]
    label = display_name(name)
    if label in _VARIANT_COLORS or label.endswith(("-grid", "-tree", "-strip", "-rand-seed")):
        line = "--" if line == "-" else "-."
    return _VARIANT_COLORS.get(label, color), marker, line


def color(name):
    return style(name)[0]


def marker(name):
    return style(name)[1]


def line_style(name):
    return style(name)[2]


def hollow_marker(name):
    return _base(name) in _HOLLOW


def line_style_kwargs(name):
    shade, symbol, line = style(name)
    hollow = hollow_marker(name)
    return dict(color=shade, marker=symbol, linestyle=line,
                # markersize=5.5 if symbol == "^" else 4.5,
                markersize=7 if symbol is TREE_MARKER else 5.5 if symbol == "^" else 4.5,
                markerfacecolor="white" if hollow else shade,
                markeredgecolor=shade if hollow else "#252525",
                markeredgewidth=1 if hollow else .5)


def scatter_style(name):
    shade, symbol, _ = style(name)
    hollow = hollow_marker(name)
    return dict(color="white" if hollow else shade, marker=symbol,
                # s=45 if symbol == "^" else 30,
                s=60 if symbol is TREE_MARKER else 45 if symbol == "^" else 30,
                edgecolors=shade if hollow else "#252525",
                linewidths=1 if hollow else .5)


def algorithm_order(name):
    label = display_name(name)
    base = _base(label)
    if base not in _ORDER:
        return len(_ORDER), False, ""
    return _ORDER[base], label != base, label.casefold()


def ordered_legend(handles, labels):
    entries = sorted(zip(handles, labels, strict=True), key=lambda entry: algorithm_order(entry[1]))
    return tuple(zip(*entries)) if entries else ([], [])


def read_csv(*args, **kwargs):
    """Read benchmark exports written before or after the CLUSTERFUCKS-AM-bio rename."""
    import pandas as pd

    frame = pd.read_csv(*args, **kwargs)
    frame.columns = frame.columns.str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    for column in frame.select_dtypes(include=["object", "string"]):
        frame[column] = frame[column].str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    return frame
