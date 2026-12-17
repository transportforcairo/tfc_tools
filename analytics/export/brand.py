"""tfc_tools.analytics.export.brand

TfC house style, as constants. Both the HTML report and the Excel workbook read
their colours and fonts from here, so the two outputs never drift apart and a
brand refresh is a one-file change.

Values follow the TfC Design Guideline and StyleGuide v1.
"""

from __future__ import annotations

# ---- core identity ---------------------------------------------------------

TFC_BLUE = "#1441BC"        # wordmark and rosette logo
BRAND_ORANGE = "#FF7C00"
BRAND_YELLOW = "#FFD300"

# ---- blue family -----------------------------------------------------------

BLUE_DARK = "#295598"
BLUE_PRIMARY = "#4671B7"
BLUE_MID_DARK = "#2D4EA2"
BLUE_MID = "#8EAAD9"
BLUE_LIGHT = "#B4C6E6"
BLUE_LIGHTEST = "#D9E3F4"

# ---- orange family ---------------------------------------------------------

ORANGE_STRONG = "#ED7D2D"
ORANGE_PRIMARY = "#EE7D2F"
ORANGE_MID = "#FAAF65"
ORANGE_LIGHT = "#FDCA99"

# ---- yellow family ---------------------------------------------------------

YELLOW_STRONG = "#FCD407"
YELLOW_PRIMARY = "#FEC00F"
YELLOW_MID = "#FEDA64"
YELLOW_LIGHT = "#FCE699"

# ---- neutrals --------------------------------------------------------------

OFF_WHITE = "#F4F6F6"
GREY_VERY_LIGHT = "#D8D9D9"
GREY_LIGHT = "#BFBFBF"
GREY_MID = "#A4A4A4"
GREY_DARK = "#7F8080"
GREY_DEEP = "#595959"    # body text colour — never pure black

TEXT_COLOUR = GREY_DEEP

# ---- typography ------------------------------------------------------------
# Gill Sans MT and Tahoma are the document fonts. Browsers on Linux will not
# have Gill Sans MT, so the stacks fall back sensibly without changing the feel.

FONT_BODY = "'Gill Sans MT', 'Gill Sans', Calibri, 'Segoe UI', sans-serif"
FONT_HEADING = "Tahoma, 'Segoe UI', Verdana, sans-serif"

# Excel needs single font names, not CSS stacks.
XLSX_FONT_BODY = "Gill Sans MT"
XLSX_FONT_HEADING = "Tahoma"

# ---- chart palettes --------------------------------------------------------

# Categorical sequence for series that are not modes. Blue leads because it is
# the primary brand colour; orange and amber follow for contrast.
CATEGORICAL = [
    BLUE_PRIMARY, ORANGE_PRIMARY, BLUE_DARK, YELLOW_PRIMARY,
    BLUE_MID, ORANGE_MID, BLUE_LIGHT, YELLOW_MID,
]

# Sequential ramp for magnitude (flow, boardings, departures per hour).
# Light to dark blue.
SEQUENTIAL_BLUE = [BLUE_LIGHTEST, BLUE_LIGHT, BLUE_MID, BLUE_PRIMARY, BLUE_DARK]

# Speed ramp. Deliberately reversed relative to magnitude: slow segments are the
# problem, so slow reads as orange (attention) and fast as blue (fine).
SPEED_RAMP = [ORANGE_STRONG, ORANGE_MID, YELLOW_MID, BLUE_MID, BLUE_DARK]

# ---- shared performance scale --------------------------------------------
#
# ONE five-step scale for every "how well is this performing" measure across all
# analytics, ordered worst to best. Speed uses it so slow reads red and fast
# reads green; headway regularity uses it so heavily bunched reads red and
# coordinated reads green. A reader who has learned the colours on one figure
# reads the next one without consulting its legend, which is the whole point of
# standardising it.
#
# Values are the five-class ColorBrewer RdYlGn scheme — a published,
# perceptually ordered ramp rather than an ad hoc pick. This is a deliberate
# departure from the TfC categorical palette, because red-for-bad and
# green-for-good is read before any legend is, and fighting that convention
# costs more in comprehension than it gains in brand consistency.
PERFORMANCE_RAMP = ["#D7191C", "#FDAE61", "#FFDF61", "#A6D96A", "#1A9641"]

# Used wherever a class exists but the data cannot support it.
NO_DATA_COLOUR = GREY_LIGHT

# Traffic-light ramp for speed maps, red (slow) through to green (fast).
#
# This is a deliberate departure from the TfC palette. Readers of a speed map —
# including engineers and city officials who are not transport specialists —
# read red as congestion and green as free flow before they read any legend, and
# fighting that convention costs more in comprehension than it gains in brand
# consistency. Values are the five-class ColorBrewer RdYlGn scheme, which is a
# published, perceptually ordered ramp rather than an ad hoc pick.
#
# Charts and non-speed maps continue to use the brand palettes above.
SPEED_RAMP_TRAFFIC = list(PERFORMANCE_RAMP)

# Diverging ramp through off-white, for measures with a meaningful centre
# (e.g. gender split as percentage-point deviation from the network mean).
DIVERGING = [ORANGE_STRONG, ORANGE_MID, OFF_WHITE, BLUE_MID, BLUE_DARK]

# Transport mode colours, applied automatically when a chart splits by vehicle
# type. Keys are lowercased for matching; unmatched modes fall back to
# CATEGORICAL in order.
MODE_COLOURS = {
    "light truck": "#295598",
    "heavy truck": "#4671B7",
    "cta bus": "#4472C4",
    "bus": "#4472C4",
    "minibus": "#ED7D31",
    "minibus (cta)": "#ED7D31",
    "minibus (coop)": "#FEDA64",
    "microbus": "#FEC00F",
    "van": "#FCE699",
    "taxi": "#FFC000",
}


def colour_for_mode(name: str, fallback_index: int = 0) -> str:
    """Return the brand colour for a vehicle type, or a categorical fallback."""
    if not name:
        return CATEGORICAL[fallback_index % len(CATEGORICAL)]
    return MODE_COLOURS.get(
        str(name).strip().lower(),
        CATEGORICAL[fallback_index % len(CATEGORICAL)],
    )


def ramp_colour(value: float, vmin: float, vmax: float, ramp=None) -> str:
    """Pick a colour from a ramp by linear position between vmin and vmax.

    Discrete rather than interpolated: with five stops that is enough
    resolution for a report map and it keeps the legend readable.
    """
    ramp = ramp or SEQUENTIAL_BLUE
    if vmax <= vmin or value is None:
        return ramp[0]
    try:
        position = (float(value) - vmin) / (vmax - vmin)
    except (TypeError, ValueError):
        return ramp[0]
    position = max(0.0, min(1.0, position))
    index = int(round(position * (len(ramp) - 1)))
    return ramp[index]


# ---- number formatting (StyleGuide section 1.4) ----------------------------

def fmt_number(value, decimals: int = 2) -> str:
    """Comma thousands separator, maximum two decimal places, em dash for null."""
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if number != number:  # NaN
        return "—"
    if decimals == 0:
        return f"{number:,.0f}"
    return f"{number:,.{decimals}f}"


def fmt_percent(value, decimals: int = 1) -> str:
    """Percentage with the symbol, as used in running text."""
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if number != number:
        return "—"
    return f"{number:,.{decimals}f}%"
