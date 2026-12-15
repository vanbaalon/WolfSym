"""The citation registry (cpp/core/cite.hpp, wolfsymb.citations)."""
import wolfsymb as ws
from wolfsymb import citations
from wolfsymb.hpl_algebra import kn_shift, sv_transform, zeta_reg
from wolfsymb.mathematica_bridge import Session

z, s, t, eps = ws.symbols("z s t eps")


def test_track_collects_the_papers_of_the_algorithms_that_ran():
    with citations.track() as c:
        sv_transform([0, 0, 1, 1], z, "conj")
    assert {"Brown2004svmpl", "DixonDuhrPennington2012", "Schnetz2014graphical"} <= set(c.keys)
    assert "SchlottererStieberger2013" not in c.keys
    with citations.track() as outer:
        with citations.track() as inner:
            kn_shift(ws.parse("svhpl(z, 0)"), z, s, t)
        zeta_reg(1, [2], eps)
    assert "SchlottererStieberger2013" in inner.keys and "JacksonRenWangWen2026" not in inner.keys
    assert {"SchlottererStieberger2013", "JacksonRenWangWen2026"} <= set(outer.keys)


def test_every_cited_key_has_an_entry():
    with citations.track() as c:
        sv_transform([0, 1, 1], z, "1/z")
        ws.evaluate(ws.parse("svhpl(1/3 + I/2, 0, 1)"), backend="arb", digits=20)
        ws.zeta_reduce(ws.parse("mzv(3, 1)"))
    for k in c.keys:
        assert citations.entry(k).startswith("@")
    bib = c.bibtex()
    assert bib.startswith("@software{WolfSymb") and "Hart2010FLINT" in bib and "uses =" not in bib
    assert "Johansson2017Arb" in c.keys


def test_session_counts_reset_and_registration():
    citations.reset()
    assert citations.used() == {}
    keys = citations.register("@article{Someone2027, author = {Someone}, title = {A method}, year = {2027}}")
    assert keys == ["Someone2027"]
    citations.use("Someone2027")
    citations.use("Someone2027")
    assert citations.used()["Someone2027"] == 2
    r, ks = citations.cite(sv_transform, [0, 1], z, "conj")
    assert "Brown2004svmpl" in ks
    assert "% NoSuchKey: no BibTeX entry registered" in citations.bibtex(["NoSuchKey"])


def test_bibtex_file_parses():
    assert len(citations.entries()) > 30
    for k in citations.entries():
        e = citations.entry(k)
        assert e.count("{") == e.count("}"), k


def test_bridge_scopes():
    S = Session()
    hep = lambda fn, **a: S.handle({"op": "hep", "fn": fn, "args": a})["output"]
    i = int(hep("cite_begin"))
    hep("sv_transform", word=[0, 0, 1, 1], z="z", kind="conj")
    keys = hep("cite_end", id=i)
    assert '"Brown2004svmpl"' in keys
    assert hep("cite_bibtex", keys=["Brown2004svmpl"]).startswith('"@software{WolfSymb')
