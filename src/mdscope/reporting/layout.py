"""Page dimensions and drawing charges shared by resource admission and rendering.

Every saved composition asks these functions for its page size, and the
presentation budget charges the same size at the same resolution, so a
change of ``FigureStyle.size_scale`` or ``dpi`` changes admission and output
together. The module is pure: it never imports a plotting library.
"""

from ..contracts.reporting import FigureStyle
from ..errors import ResourceRefusal, needs

DEFAULT_STYLE = FigureStyle()

# Saved compositions page their facets, tiles and panels in these bounded units.
LINE_ROWS = 3
CATEGORIES_PER_PAGE = 24
MAP_PANELS = 6
# Bytes charged per drawn artist. A spatial map's cells are points of one scatter collection per panel, not
# artists: rendering added about 0.4–0.6 KiB per cell (SVG) and 0.25 KiB (PNG) beyond the page raster, measured
# for 9,600 to 153,600 cells on one page (#411), so a cell is charged 2 KiB.
ARTIST_BYTES = 16_384
MAP_CELL_BYTES = 2_048
ATLAS_TILE = 24
ATLAS_PANELS = 3


def _scaled(style, width, height):
    return width * style.size_scale, height * style.size_scale


def line_page(rows, contrast, style=DEFAULT_STYLE, *, series=1):
    """Give large legends their own space beside each profile."""
    width = 8.8 if series > 3 else 5.6
    return _scaled(style, width * (1 + contrast), max(3., .35 * series + .8) * rows)


def category_capacity(series):
    """Keep the number of vertically offset marks per page bounded."""
    return CATEGORIES_PER_PAGE if series <= 3 else max(1, 48 // series)


def category_heights(labels, series, height=0.):
    return max(2., height, max(.45, .16 * series) * labels), .28 * series + .25


def category_page(columns, labels, style=DEFAULT_STYLE, *, series=1, height=0.):
    """Reserve separate space for category rows and panel legends."""
    return _scaled(style, 6. * columns, sum(category_heights(labels, series, height)) + 1.65)


def map_page(panels, style=DEFAULT_STYLE):
    """At most three map panels per row."""
    return _scaled(style, 5.2 * min(3, panels), 4.6 * ((panels + 2) // 3))


def atlas_tile(columns, rows, panels, style=DEFAULT_STYLE):
    """``panels`` side-by-side matrices of ``rows`` × ``columns`` cells."""
    return _scaled(style, max(4., .25 * columns + 2.) * panels, max(3.8, .22 * rows + 2.4))


def connection_page(style=DEFAULT_STYLE):
    return _scaled(style, 10., 4.5)


def scalar_page(columns, forest_rows, style=DEFAULT_STYLE, *, systems=1, tick_lines=1, title_lines=1, key_lines=0):
    """Reserve one horizontal slot per system and vertical space per printed line."""
    width = max(5.6, columns * max(3.6, 1.1 + .55 * systems))
    heights = [2.8 + .21 * (tick_lines + title_lines - 2),
               *(1.25 + .32 * rows for rows in forest_rows)]
    if key_lines:
        heights.append(.25 + .22 * key_lines)
    return _scaled(style, width, sum(heights)), heights


def structural_page(contrast, chains, style=DEFAULT_STYLE, *, series=1):
    if series > 3:
        return line_page(chains, contrast, style, series=series)
    return _scaled(style, 5.6 * (1 + contrast), max(3.2, 2.8 * chains))


def page_charge(width, height, artists, style=DEFAULT_STYLE, artist_bytes=ARTIST_BYTES):
    """Bytes one page may hold while it is drawn and encoded.

    Three RGBA surfaces at ``style.dpi`` cover drawing, encoding and
    transient copies; Python artists and layout metadata are charged
    separately from raster storage.
    """
    return int(3 * 4 * style.dpi ** 2 * width * height) + artist_bytes * artists + (1 << 20)


def admit_page(width, height, artists, budget_bytes, style=DEFAULT_STYLE, artist_bytes=ARTIST_BYTES):
    charge = page_charge(width, height, artists, style, artist_bytes)
    if charge > budget_bytes:
        raise ResourceRefusal(needs("A rendered page's surfaces", charge, budget_bytes) + "; lower style.dpi or "
                              "style.size_scale, narrow the selection or run with more memory")
    return charge
