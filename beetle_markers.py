"""Vector beetle markers, using the original cartoon SVG coordinates."""
from matplotlib.path import Path
from matplotlib.transforms import Affine2D
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerBase

INK = '#252525'


def _ellipse(x, y, rx, ry):
    return Path.unit_circle().transformed(Affine2D().scale(rx, ry).translate(x, y))


def _path(points, codes=None):
    return Path(points, codes or [Path.MOVETO] + [Path.LINETO] * (len(points) - 1))


def _marker(*paths):
    # All layers must have the same marker normalization, including the eyes.
    transform = Affine2D().translate(-60, -65).scale(1 / 130, -1 / 130)
    return Path.make_compound_path(
        *(p.transformed(transform) for p in paths),
        Path([(-.5, -.5), (.5, .5)], [Path.MOVETO, Path.MOVETO]),
    )


legs = []
tips = []
for s in (-1, 1):
    legs.extend([
        _path([(60+s*20, 53), (60+s*39, 42), (60+s*46, 46)]),
        _path([(60+s*23, 70), (60+s*46, 70)]),
        _path([(60+s*20, 87), (60+s*40, 100), (60+s*46, 97)]),
        _path([(60+s*8, 34), (60+s*13, 17), (60+s*25, 13)],
              [Path.MOVETO, Path.CURVE3, Path.CURVE3]),
    ])
    tips.append(_ellipse(60+s*25, 13, 3.5, 3.5))

# (marker, face color role, edge color, stroke width in SVG units)
_LAYERS = (
    (_marker(*legs), 'none', INK, 4.5),
    (_marker(*tips, _ellipse(60, 37, 23, 18)), INK, 'none', 0),
    (_marker(_ellipse(60, 75, 27, 29)), 'body', INK, 2.5),
    (_marker(_path([(60, 46), (60, 104)])), 'none', INK, 2.5),
    (_marker(*[_ellipse(x, 32, 7, 7) for x in (51, 69)]), 'white', 'none', 0),
    (_marker(*[_ellipse(x+1, 31, 3.5, 3.5) for x in (51, 69)]), INK, 'none', 0),
)


def _layer_kwargs(shade, size):
    for marker, face, edge, width in _LAYERS:
        yield dict(marker=marker, markersize=size,
                   markerfacecolor=shade if face == 'body' else face,
                   markeredgecolor=edge, markeredgewidth=width*size/130,
                   linestyle='none', solid_capstyle='round')


def plot_beetles(ax, x, y, *, color, size=11, linestyle='-', label=None, **kwargs):
    """Draw a normal data line plus vector beetles; return the main Line2D."""
    line, = ax.plot(x, y, color=color, linestyle=linestyle, label=label, **kwargs)
    line._beetle = (color, size)
    for layer in _layer_kwargs(color, size):
        ax.add_line(Line2D(line.get_xdata(), line.get_ydata(), **layer,
                           zorder=line.get_zorder()+.01, label='_nolegend_',
                           alpha=line.get_alpha(), clip_on=line.get_clip_on()))
    return line


def scatter_beetles(ax, x, y, *, color, size=11, label=None, **kwargs):
    """Draw vector beetles without a connecting line; size is in points."""
    return plot_beetles(ax, x, y, color=color, size=size, linestyle='none',
                        label=label, **kwargs)


class BeetleLegendHandler(HandlerBase):
    def create_artists(self, legend, orig_handle, xdescent, ydescent,
                       width, height, fontsize, trans):
        shade, size = orig_handle._beetle
        y = (height-ydescent)/2
        x = -xdescent + width/2
        line = Line2D([-xdescent, width-xdescent], [y, y])
        self.update_prop(line, orig_handle, legend)
        line.set_marker('None')
        line.set_transform(trans)
        artists = [line]
        for layer in _layer_kwargs(shade, size*legend.markerscale):
            artists.append(Line2D([x], [y], **layer, transform=trans))
        return artists


def beetle_handler_map(handles):
    """Pass to ax.legend(handler_map=...) alongside your existing legend order."""
    return {h: BeetleLegendHandler() for h in handles if hasattr(h, '_beetle')}
