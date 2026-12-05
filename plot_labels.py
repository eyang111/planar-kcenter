"""Shared algorithm names, plotting styles, and legend order."""

from beetle_markers import (
    plot_beetles,
    scatter_beetles,
    beetle_handler_map,
)

AM = "CLUSTERFUCKS-AM"
AM_BIO = "CLUSTERFUCKS-AM-bio"
LEGACY_AM_BIO = "CLUSTERFUCKS-AM (bio)"
HOPPER_GONZALEZ = "Hopper / Gonzalez"
PLANAR_COMPARISON_METHODS = (AM, AM_BIO, "CLUSTERFUCKS-W", "CLUSTERFUCKS-L", "centroid", "hopper")

BEETLE_SIZE = 13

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
    "CLUSTERFUCKS-W11": ("#E66C00", "^", "--"),
    "CLUSTERFUCKS-W-best4": ("#60C4A5", "^", "--"),

    "centroid": ("#0072B2", "s", "-"),
    "centroid-best4": ("#56B4E9", "s", "--"),

    # Baselines
    "Hopper": ("#F07867", "o", ":"),
    "Treehopper": ("#84B302", "o", ":"),
    "Gonzalez": ("#252525", "o", "--"),
    "scValue": ("#A65353", "p", "-"),
    "GeoSketch": ("#795548", "D", "-."),
    "Max Coverage": ("#66849B", "X", "-"),
    "Greedy Set Cover": ("#3B4992", "P", "-"),
    "Uniform": ("#AAAAAA", "o", ":"),
    "Random": ("#656565", "v", "--"),
    "Sampled 20": ("#526E92", "h", "-."),
    "Full-training 1-NN": ("#333333", "*", "--"),
}

# Extra variants need distinct shades when plotted beside their base methods.
_VARIANT_COLORS = {
    "CLUSTERFUCKS-L-grid": "#AC7400",
    "CLUSTERFUCKS-L+LS": "#B27B00",
    "CLUSTERFUCKS-AM+LS": "#A62262",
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
    "Hopper-best4": "#C65343",
    "Hopper+LS": "#C65343",
    "Gonzalez-grid": "#666666",
    "Gonzalez-scan": "#A0A0A0",
    "Treehopper32": "#6B6410",
    "Max Coverage-any": "#9498B8",
    "Max Coverage+LS": "#4B6478",
    "Greedy Set Cover+LS": "#222E6E",
    "Random+LS": "#424242",
}

_HOLLOW = {"Gonzalez", "GeoSketch", "Uniform"}
_BEETLES = {"Hopper", "Treehopper"}

_ORDER = {name: rank for rank, name in enumerate(_STYLES)}

_ALIASES = {
    "hopper": "Hopper", "treehopper": "Treehopper", "farthest": "Gonzalez",
    "Farthest First": "Gonzalez", "maxcov": "Max Coverage", "greedySC": "Greedy Set Cover", "random": "Random",
    "uniform-sample": "Uniform", "sampled20": "Sampled 20",
    "CLUSTERFUCKS-AM (zero offset)": "Zero-offset AM",
    "all-train-1nn": "Full-training 1-NN",
}

_VARIANT_NAMES = {
    "hopper-best4": "Hopper-best4", "hopper+LS": "Hopper+LS", "treehopper32": "Treehopper32",
    "farthest-grid": "Gonzalez-grid", "farthest-scan": "Gonzalez-scan",
    "maxcov-any": "Max Coverage-any", "maxcov+LS": "Max Coverage+LS",
    "greedySC+LS": "Greedy Set Cover+LS", "random+LS": "Random+LS",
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


def is_beetle(name):
    return _base(name) in _BEETLES


def line_style_kwargs(name):
    shade, symbol, line = style(name)
    hollow = hollow_marker(name)
    return dict(
        color=shade,
        marker=symbol,
        linestyle=line,
        markersize=5.5 if symbol == "^" else 4.5,
        markerfacecolor="white" if hollow else shade,
        markeredgecolor=shade if hollow else "#252525",
        markeredgewidth=1 if hollow else .5,
    )


def scatter_style(name):
    shade, symbol, _ = style(name)
    hollow = hollow_marker(name)
    return dict(
        color="white" if hollow else shade,
        marker=symbol,
        s=45 if symbol == "^" else 30,
        edgecolors=shade if hollow else "#252525",
        linewidths=1 if hollow else .5,
    )


def plot_algorithm(ax, x, y, name, *, marker_scale=1, **kwargs):
    """Plot an algorithm using its shared style, including beetle markers."""
    if is_beetle(name):
        options = dict(
            color=color(name),
            size=BEETLE_SIZE * marker_scale,
            linestyle=line_style(name),
            label=display_name(name),
        )
        return plot_beetles(ax, x, y, **(options | kwargs))

    options = line_style_kwargs(name)
    options["markersize"] *= marker_scale
    options["label"] = display_name(name)
    return ax.plot(x, y, **(options | kwargs))[0]


def scatter_algorithm(ax, x, y, name, *, marker_scale=1, **kwargs):
    """Scatter an algorithm using its shared style, including beetle markers."""
    if is_beetle(name):
        options = dict(
            color=color(name),
            size=BEETLE_SIZE * marker_scale,
            label=display_name(name),
        )

        # Convert scatter-specific arguments to Line2D arguments.
        kwargs = kwargs.copy()
        if "s" in kwargs:
            options["size"] = kwargs.pop("s") ** .5
        kwargs.pop("edgecolors", None)
        kwargs.pop("linewidths", None)
        kwargs.pop("marker", None)

        return scatter_beetles(ax, x, y, **(options | kwargs))

    options = scatter_style(name)
    options["s"] *= marker_scale ** 2
    options["label"] = display_name(name)
    return ax.scatter(x, y, **(options | kwargs))


def errorbar_algorithm(ax, x, y, name, *, xerr=None, yerr=None, ecolor=None,
                       elinewidth=None, capsize=None, **kwargs):
    """Keep error bars and use the algorithm glyph for the central values."""
    errors = dict(xerr=xerr, yerr=yerr, ecolor=ecolor, elinewidth=elinewidth, capsize=capsize)
    if not is_beetle(name):
        options = line_style_kwargs(name)
        options["label"] = display_name(name)
        return ax.errorbar(x, y, **errors, **(options | kwargs))
    line = plot_algorithm(ax, x, y, name, **kwargs)
    ax.errorbar(x, y, fmt="none", color=line.get_color(), lw=line.get_linewidth(),
                zorder=line.get_zorder() - .1, **errors)
    return line


def algorithm_order(name):
    label = display_name(name)
    base = _base(label)
    if base not in _ORDER:
        return len(_ORDER), False, ""
    return _ORDER[base], label != base, label.casefold()


def ordered_legend(handles, labels):
    entries = sorted(
        zip(handles, labels, strict=True),
        key=lambda entry: algorithm_order(entry[1])
    )
    return tuple(zip(*entries)) if entries else ([], [])


def algorithm_legend(ax, handles=None, labels=None, *, sort=True, **kwargs):
    """Draw an ordered legend, preserving multicolored beetle markers."""
    if handles is None:
        handles, inferred_labels = ax.get_legend_handles_labels()
        if labels is None:
            labels = inferred_labels
    else:
        handles = list(handles)
        if labels is None:
            labels = [handle.get_label() for handle in handles]
    if sort:
        handles, labels = ordered_legend(handles, labels)
    handlers = kwargs.pop("handler_map", {}) or {}
    handlers = handlers | beetle_handler_map(handles)

    return ax.legend(handles, labels, handler_map=handlers, **kwargs)


def read_csv(*args, **kwargs):
    """Read benchmark exports written before or after the CLUSTERFUCKS-AM-bio rename."""
    import pandas as pd

    frame = pd.read_csv(*args, **kwargs)
    frame.columns = frame.columns.str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    for column in frame.select_dtypes(include=["object", "string"]):
        frame[column] = frame[column].str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    return frame
