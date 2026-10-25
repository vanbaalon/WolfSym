"""Native-expression to portable renderer integration and adversarial contracts."""
import json
import shutil
import xml.etree.ElementTree as ET
import pytest
from wolfsymb import symbols, symbol, sin, exp, sqrt, cancel, function, context
from wolfsymb import viz

x, a = symbols('x a')


def test_native_provenance_and_immutable_roundtrip():
    f = viz.explore(sin(a*x), x=(-3, 3), parameters={a: viz.slider(.1, 4, value=1)})
    assert viz.Figure.from_json(f.to_json()) == f
    spec = f.spec.to_dict()
    assert spec['layers'][0]['source']['expression_hash']
    assert spec['layers'][0]['source']['context_hash'] == x.context.id
    spec['domain'][0] = 100
    assert f.spec.to_dict()['domain'] == [-3, 3]
    assert f.spec.digest == viz.VisualSpec.from_json(f.to_json()).digest


def test_symbol_identity_is_not_printed_name():
    positive = symbol('x', positive=True)
    with pytest.raises(ValueError, match='ambiguous'):
        viz.plot(x+positive, x=(-1, 1))
    f = viz.plot(positive, variable=positive, domain=(0, 1))
    assert f.spec.to_dict()['layers'][0]['source']['symbols'][0]['assumptions'] != 0
    with pytest.raises(ValueError):
        viz.plot(sin(a*x), x=(-1, 1))


@pytest.mark.parametrize('bad', [(2, -2), (0, float('inf')), (1, 1)])
def test_bad_ranges(bad):
    with pytest.raises(ValueError):
        viz.plot(x, x=bad)


def test_unknown_functions_rejected_without_execution():
    with pytest.raises(ValueError, match='no kernel-free evaluator'):
        viz.plot(function('hostileCallback', 1)(x), x=(-1, 1))


def test_schema_limits_and_no_code():
    spec = viz.plot(x, x=(-1, 1)).spec.to_dict()
    spec['layers'][0]['program'][0] = {'op':'eval', 'value':'alert(1)'}
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(spec)
    with pytest.raises(ValueError):
        viz.VisualSpec.from_json('x'*1_000_001)
    with pytest.raises(ValueError):
        viz.plot(x, x=(-1, 1), width=10**8)
    with pytest.raises(ValueError):
        viz.VisualSpec.from_json('{"schema":"wolfsymb.visual/2"}')


def test_offline_html_is_self_contained_and_label_data_is_escaped():
    f = viz.plot(x, x=(-1, 1), title='</script><script>alert(1)</script>')
    html = f.to_html()
    assert '\\u003c/script' in html
    assert '<script>alert(1)</script>' not in html
    assert 'connect-src' in html and 'sha256-' in html
    assert '<script src=' not in html
    assert 'sandbox="allow-scripts allow-downloads"' in f._repr_html_()


node = pytest.mark.skipif(shutil.which('node') is None, reason='Node needed for canonical SVG export')


@node
def test_hole_and_original_domain_survive_to_renderer():
    original = (x*x-1)/(x-1)
    f = viz.plot(original, x=(-3, 3))
    assert 1 in f.diagnostics()['layers'][0]['exclusions']
    svg = f.to_svg()
    assert 'Excluded point' in svg
    ET.fromstring(svg)
    # The kernel has no analytic-domain provenance after explicit cancellation.
    simplified = viz.plot(cancel(original), x=(-3, 3), exclusions=[1])
    assert simplified.diagnostics()['layers'][0]['exclusions'] == [1]
    assert viz.plot(cancel(original), x=(-3, 3)).diagnostics()['layers'][0]['exclusions'] == []


@node
def test_guard_root_moves_with_parameter():
    first = viz.plot(1/(x-a), x=(-3, 3), parameters={a:viz.slider(-2, 2, value=.75)})
    assert first.diagnostics()['layers'][0]['exclusions'] == [.75]


@node
@pytest.mark.parametrize('e', [sin(1/x), exp(1000*x), sqrt(x)])
def test_adversarial_samples_never_export_nonfinite_geometry(e):
    f = viz.plot(e, x=(-1, 1))
    svg = f.to_svg()
    assert 'NaN' not in svg and 'Infinity' not in svg
    assert f.diagnostics()['evaluations'][0] <= 8192


@node
def test_svg_is_deterministic_vector_math_and_has_manifest(tmp_path):
    f = viz.plot(sin(x), x=(-3, 3), title=r'\frac{\sin x}{x}', xlabel=r'\alpha_1')
    svg = f.to_svg()
    assert f.to_svg() == svg
    assert '<metadata>' in svg and 'data-mml-node' in svg
    assert '<image' not in svg and '<foreignObject' not in svg
    f.save(tmp_path/'figure.svg')
    f.save(tmp_path/'figure.html')
    f.save(tmp_path/'figure.json')
    assert viz.Figure.from_json((tmp_path/'figure.json').read_text()) == f


def test_slider_preserves_requested_initial_value_and_validates_explicit_steps():
    assert viz.slider(.2, 5, value=1.5).value == 1.5
    assert viz.slider(.2, 5, value=1.5).step is None
    with pytest.raises(ValueError, match='align'):
        viz.slider(0, 1, value=.15, step=.1)
    assert viz.slider(0, 1, value=.2, step=.1).step == .1


@node
def test_optional_pdf_png_export(tmp_path):
    pytest.importorskip('cairosvg')
    f = viz.plot(sin(x), x=(-3, 3), xlabel=r'\alpha_1')
    f.save(tmp_path/'figure.pdf')
    f.save(tmp_path/'figure.png')
    assert (tmp_path/'figure.pdf').read_bytes().startswith(b'%PDF')
    assert (tmp_path/'figure.png').read_bytes().startswith(b'\x89PNG')
    manifest = json.loads((tmp_path/'figure.pdf.manifest.json').read_text())
    assert manifest['spec_digest'] == f.spec.digest
    assert manifest['rasterized_layers'] == []
    assert json.loads((tmp_path/'figure.png.manifest.json').read_text())['rasterized_layers'] == ['figure']


def test_exact_constant_domain_and_shared_exclusion_iterable():
    from wolfsymb import pi
    f = viz.plot([sin(x), x], x=(-pi, pi), exclusions=iter([0]))
    spec = f.spec.to_dict()
    assert 3.14 < spec['domain'][1] < 3.15
    assert all(l['exclusions'] == [0] for l in spec['layers'])
    with pytest.raises(ValueError, match='real constants'):
        viz.plot(x, x=(-a, a))
