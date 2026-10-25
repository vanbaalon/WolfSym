"""Generate kernel-independent graphics artifacts from real WolfSymb expressions.

Run: python examples/visual_system.py --output /path/to/gallery
Open any resulting HTML, then stop Python: all controls still work offline.
"""
from __future__ import annotations
import argparse
from pathlib import Path
from wolfsymb import symbols, sin, cos
from wolfsymb import viz


def gallery(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    x, a, b = symbols('x a b')
    figures = {
        'explore': viz.explore(sin(a*x)/(1+b*x*x), x=(-8, 8),
            parameters={a: viz.slider(.2, 5, value=1.5), b: viz.slider(0, 2, value=.25)},
            title=r'f(x;a,b)=\frac{\sin(ax)}{1+b x^2}', ylabel='f(x;a,b)'),
        'hole': viz.plot((x*x-1)/(x-1), x=(-3, 3), title=r'\frac{x^2-1}{x-1}', yrange=(-3, 5)),
        'pole': viz.explore(1/(x-a), x=(-3, 3), parameters={a:viz.slider(-2, 2, value=1)},
                            title=r'\frac{1}{x-a}', yrange=(-8, 8)),
        'oscillation': viz.plot(sin(1/x), x=(-1, 1), title=r'\sin(1/x)', yrange=(-1.2, 1.2)),
        'curves': viz.plot([sin(x), cos(x)], x=(-8, 8), title=r'\sin x\quad\mathrm{and}\quad\cos x'),
    }
    for name, figure in figures.items():
        figure.save(output/f'{name}.html')
        figure.save(output/f'{name}.json')
        figure.save(output/f'{name}.svg')
    return figures


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', default='visual-gallery')
    args = parser.parse_args()
    gallery(args.output)
    print(f'Offline figures saved in {Path(args.output).resolve()}')
