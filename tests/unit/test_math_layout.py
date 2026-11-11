"""BTL presentation is deterministic, lossless across pages, and engine-independent."""
import re
from concurrent.futures import ThreadPoolExecutor
import pytest
from wolfsymb.math_layout import layout_latex, line_break_latex

SUM = ' + '.join(r'a_{'+str(i)+'}' for i in range(100))


def test_small_and_width_units():
    assert line_break_latex(r'\frac{1}{2}', 40) == r'\frac{1}{2}'
    assert layout_latex(SUM, 25) == layout_latex(SUM, page_width_px=500, font_size_px=20)


def test_width_pagination_and_all_terms_retained():
    wide = layout_latex(SUM, 70, max_rows=3)
    narrow = layout_latex(SUM, 20, max_rows=3)
    assert narrow['totalPages'] > wide['totalPages'] > 1
    for result in (wide, narrow):
        assert result['result'] == result['pages'][0]
        assert len(result['pages']) == result['totalPages']
        assert re.findall(r'a_\{\d+\}', ''.join(result['pages'])) == re.findall(r'a_\{\d+\}', SUM)
        assert all(p.count('\\\\') < 3 for p in result['pages'])


def test_no_pagination_and_existing_layout_preserved():
    assert layout_latex(SUM, 20, max_rows=0)['totalPages'] == 1
    s = r'\begin{aligned}a&=1\\b&=2\end{aligned}'
    assert line_break_latex(s, 5) == s


def test_matrix_pagination_preserves_rows_and_environment():
    s = r'\left[\begin{matrix}' + r'\\'.join(str(i)+'&'+str(i+20) for i in range(11)) + r'\end{matrix}\right]'
    r = layout_latex(s, 40, max_rows=4)
    assert r['totalPages'] == 3
    assert [p.count('\\\\') for p in r['pages']] == [3,3,2]
    assert all(p.startswith(r'\left[\begin{matrix}') and p.endswith(r'\end{matrix}\right]') for p in r['pages'])
    nested = r'\begin{aligned}a&=\begin{matrix}1\\2\end{matrix}\\b&=3\\c&=4\end{aligned}'
    assert layout_latex(nested, 40, max_rows=1)['totalPages'] == 3


def test_nested_fractions_and_delimiters_are_balanced():
    s = r'\frac{\frac{' + SUM + r'}{y}+\left(' + SUM + r'\right)}{z}'
    result = line_break_latex(s, 30)
    assert result.count('\\left') == result.count('\\right')
    assert result.count('{') == result.count('}')
    assert 'gathered' in result
    literal = r'\frac{\text{\{a\}}+x}{y}'
    assert line_break_latex(literal, 80) == literal


@pytest.mark.parametrize('kwargs', [{'page_width':0}, {'page_width':float('nan')}, {'max_rows':-1}, {'max_rows':True}, {'page_width_px':30,'font_size_px':0}])
def test_reject_invalid_configuration(kwargs):
    with pytest.raises(ValueError): layout_latex('x', **kwargs)


@pytest.mark.parametrize('text', ['x{', 'x}', '\0x', '{'*65+'x'+'}'*65, 'x'*65537])
def test_reject_invalid_or_excessive_input(text):
    with pytest.raises(ValueError): layout_latex(text)


def test_thread_safe_deterministic_and_no_kernel_change():
    expected = layout_latex(SUM, 30, max_rows=4)
    with ThreadPoolExecutor(max_workers=4) as pool:
        assert all(r == expected for r in pool.map(lambda _: layout_latex(SUM, 30, max_rows=4), range(20)))
    import wolfsymb as w
    x = w.symbol('x')
    expr = x**100 + x**50 + 1
    original = w.latex(expr)
    assert w.latex(expr, page_width=8) == line_break_latex(original,8)
    assert w.latex(expr) == original
