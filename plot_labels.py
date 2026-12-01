"""Shared display styles for the two planar AM configurations."""

AM = "CLUSTERFUCKS-AM"
AM_BIO = "CLUSTERFUCKS-AM-bio"
LEGACY_AM_BIO = "CLUSTERFUCKS-AM (bio)"
AM_COLORS = {AM: "#aa3377", AM_BIO: "#805331"}
AM_MARKERS = {AM: "^", AM_BIO: "s"}
PLANAR_COMPARISON_METHODS = (AM, AM_BIO, "CLUSTERFUCKS-W", "CLUSTERFUCKS-L", "centroid", "hopper")


def canonical_name(name):
    return AM_BIO if name == LEGACY_AM_BIO else name


def read_csv(*args, **kwargs):
    """Read benchmark exports written before or after the CLUSTERFUCKS-AM-bio rename."""
    import pandas as pd

    frame = pd.read_csv(*args, **kwargs)
    frame.columns = frame.columns.str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    for column in frame.select_dtypes(include=["object", "string"]):
        frame[column] = frame[column].str.replace(LEGACY_AM_BIO, AM_BIO, regex=False)
    return frame
