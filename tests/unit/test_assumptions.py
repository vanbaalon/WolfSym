"""Stage 2 domain, branch, scoping and source-exclusion contracts."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import io

import pytest

import wolfsymb as w
from wolfsymb.assumptions import current_assumptions
from wolfsymb.errors import AssumptionError
from wolfsymb.mathematica_bridge import Session
from wolfsymb.script import run_text

x, y, z = w.symbols("x y z")


@pytest.mark.parametrize("facts,predicate,answer", [
    ("x>=0", "x=0", None), ("x>=0", "x>0", None), ("x>=0", "x<0", False),
    ("x<0", "x>=0", False), ("x<0", "x!=0", True), ("x<=0", "x=0", None),
    ("x>=0 && x!=0", "x>0", True), ("x>0", "1/x>0", True),
    ("x>=0 && x<=0", "x=0", True), ("x>=1/2 && x<2", "x*x<4", True),
    ("x>1 && y>2", "x+y>3", True), ("x>0 && y>0", "x*y>0", True),
    ("element(x,integers) && x>0", "x>=1", True),
    ("element(x,complexes)", "element(x,reals)", None),
    ("element(x,integers)", "element(x,reals)", True),
    ("x>0", "sin(x)>0", None), ("sin(x)>0", "x>0", None),
    ("y>x", "y-x>=0", True),
])
def test_three_valued_inference(facts, predicate, answer):
    assert w.Assumptions(facts).ask(predicate) is answer


@pytest.mark.parametrize("facts", [
    "x>0 && x<=0", "x<0 && x>=0", "x=0 && x!=0", "x>=1 && x<1",
    "element(x,integers) && x>0 && x<1", "x=2 && x<1",
    "element(x,integers) && x>=0 && x<=1 && x!=0 && x!=1",
    "element(x,reals) && x^2<0", "x>y && y>=x", "x>0 && y>0 && x*y<0",
])
def test_inconsistent_facts_fail(facts):
    with pytest.raises(AssumptionError):
        w.Assumptions(facts)


@pytest.mark.parametrize("facts,expected", [
    ("x<0", -x), ("x<=0", -x), ("x>0", x), ("x>=0", x),
    ("element(x,reals)", w.abs(x)), ("element(x,complexes)", w.sqrt(x*x)),
])
def test_principal_square_root(facts, expected):
    assert w.refine(w.sqrt(x*x), facts) == expected
    assert w.simplify(w.sqrt(x*x), assumptions=facts) == expected


def test_branches_and_real_imaginary_parts():
    assert w.refine(w.log(x*y), "x>0 && y>0") == w.log(x) + w.log(y)
    assert w.refine(w.log(x*y), "x<0 && y<0") == w.log(x*y)
    assert w.refine(w.log(x*x), "element(x,reals)") == w.log(x*x)
    assert w.refine(w.log(w.exp(x)), "element(x,reals)") == x
    assert w.refine(w.log(w.exp(x))) == w.log(w.exp(x))
    assert w.refine(w.conjugate(x + w.I*y), "element(x,reals) && element(y,reals)") == x - w.I*y
    assert w.refine(w.re((x+w.I*y)**2), "element(x,reals) && element(y,reals)") == x*x-y*y
    assert w.refine(w.im(x), "element(x,reals)") == 0


def test_nested_exception_and_thread_scopes():
    with w.assuming("x>=0"):
        assert w.refine(w.sqrt(x*x)) == x
        with pytest.raises(AssumptionError):
            with w.assuming("x<0"):
                pytest.fail("contradictory body must never run")
        assert current_assumptions().ask("x>=0") is True
        with w.assuming("x!=0"):
            assert current_assumptions().ask("x>0") is True
        assert current_assumptions().ask("x>0") is None
    assert not current_assumptions().predicates
    def task(condition):
        with w.assuming(condition):
            return w.refine(w.sqrt(x*x))
    with ThreadPoolExecutor(2) as pool:
        assert list(pool.map(task, ["x>0", "x<0"])) == [x, -x]
    assert w.refine(w.sqrt(x*x)) == w.sqrt(x*x)


def test_facts_immutable_and_residuals_retained():
    facts = w.Assumptions("sin(x)>0")
    with pytest.raises(AttributeError):
        facts.predicates = ()
    assert facts.residual and facts.to_json()["residual"]
    report = w.refine(w.sqrt(x*x), facts, report=True)
    assert report["value"] == w.sqrt(x*x) and report["residual_assumptions"]
    assert w.Assumptions(facts.to_json()["predicates"]).fingerprint == facts.fingerprint


def test_native_declarations_keep_identity():
    p = w.symbol("p", positive=True)
    assert w.simplify(w.sqrt(p*p)) == p
    with pytest.raises(AssumptionError):
        w.Assumptions(w.lt(p, 0))
    n = w.symbol("n", nonnegative=True)
    assert w.refine(w.sqrt(n*n)) == n
    assert w.Assumptions().ask(w.eq(n, 0)) is None
    xp = w.symbol("x", positive=True)
    assert w.simplify(x-xp, assumptions=w.gt(x, 0)) == x-xp


def test_complex_expand_has_its_own_real_default():
    assert w.complex_expand(w.re((x+w.I*y)**2)) == x*x-y*y
    assert w.complex_expand(w.re(z*z), [z]) == w.re(z)**2-w.im(z)**2
    assert w.complex_expand(w.conjugate(z), [z]) == w.re(z)-w.I*w.im(z)
    assert w.complex_expand(w.re(w.exp(w.I*x))) == w.cos(x)
    assert w.complex_expand(w.log(x*y)) == w.log(x*y)
    assert w.re(x) != x  # no declaration has leaked
    colliding = w.symbol("complexExpandReal0")
    assert w.complex_expand(w.re(z*z)+colliding, [z]) == w.re(z)**2-w.im(z)**2+colliding


@pytest.mark.parametrize("source,expected", [
    ("FullSimplify[Sqrt[x^2],x<0]", "-x"),
    ("Refine[Sqrt[x^2],Element[x,Reals]]", "Abs[x]"),
    ("Assuming[x<=0,Refine[Sqrt[x^2]]]", "-x"),
    ("Assuming[x>=0,Solve[x^2==0,x]]", "{{x -> 0}}"),
    ("Solve[x^2==1,x,Assumptions->x<0]", "{{x -> -1}}"),
    ("Assuming[Element[x,Reals],Solve[x^2+1==0,x]]", "{}"),
    ("ComplexExpand[Re[z^2],{z}]", "Re[z]^2 - Im[z]^2"),
    ("ComplexExpand[Re[(x+I y)^2]]", "x^2 - y^2"),
    ("Re[x]", "Re[x]"),
    ("Integrate[Sqrt[m^2],x,Assumptions->m>=0]", "m*x"),
    ("FullSimplify[Sqrt[(s-4m^2)^2],m>0&&s>4m^2]", "s - 4*m^2"),
])
def test_compatibility_calculations(source, expected):
    reply = Session().eval(source)
    assert reply["ok"], reply
    assert reply["output"] == expected


def test_script_cache_keys_include_scoped_facts_and_errors_restore_scope():
    session = Session()
    session.eval("f[t_]:=Refine[Sqrt[x^2]]")
    assert session.eval("Assuming[x<0,f[1]]")["output"] == "-x"
    assert session.eval("Assuming[x>0,f[1]]")["output"] == "x"
    assert session.eval("f[1]")["output"] == "Sqrt[x^2]"
    failed = session.eval("Assuming[x>0,Assuming[x<=0,1]]")
    assert failed["error"]["code"] == "E_ASSUMPTION"
    assert session.eval("Refine[Sqrt[x^2]]")["output"] == "Sqrt[x^2]"
    assert Session().eval("Refine[Sqrt[x^2]]")["output"] == "Sqrt[x^2]"


def test_native_scopes_and_nonnegative_declaration():
    out = io.StringIO()
    it = run_text("""
check(assuming(x <= 0, sqrt(x^2)) = -x)
negativeRoot := refine(sqrt(x^2)) @ assume(x < 0)
check(negativeRoot = -x)
assume(x >= 0)
check(solve(x^2 = 0, x) = {{x -> 0}})
check(refine(sqrt(x^2)) = x)
""", out=out)
    assert it.passed == 4 and not it.failed, out.getvalue()


def test_source_exclusions_and_unknown_assumptions_are_visible():
    reply = Session().eval("Simplify[(x^2-1)/(x-1)]")
    assert reply["ok"] and reply["output"] == "x + 1"
    domains = reply["compatibility"]["domains"]
    assert domains and not domains[0]["discharged"]
    assert w.truth(w.parse(domains[0]["condition"]), {x: 1}) is False
    reply = Session().eval("Simplify[x/x]")
    assert reply["output"] == "1" and reply["compatibility"]["domains"]
    reply = Session().eval("Simplify[x^(-1/2)*x^(1/2)]")
    assert reply["output"] == "1"
    assert any(not d["discharged"] for d in reply["compatibility"]["domains"])
    reply = Session().eval("Assuming[x==1,Simplify[(x^2-1)/(x-1)]]")
    assert reply["error"]["code"] == "E_UNSUPPORTED_DOMAIN"
    reply = Session().eval("Simplify[Sqrt[x^2],Sin[x]>0]")
    assert reply["output"] == "Sqrt[x^2]"
    assert reply["compatibility"]["assumptions"][0]["residual"]
    reply = Session().eval("Simplify[Module[{x=1},1/x]]")
    assert reply["error"]["code"] == "E_MMA_COMPAT"


def test_python_condition_bearing_operations():
    report = w.simplify((x*x-1)/(x-1), report=True)
    assert report["value"] == x+1
    assert any(w.truth(p, {x: 1}) is False for p in report["required_conditions"])
    roots = w.solve([x*x], [x], assumptions="x>=0")
    assert roots.exact() == [{x: 0}] and roots.conditions == ((),)
    roots = w.solve([x*x-1], [x], assumptions="x<0", report=True)
    assert roots["value"].exact() == [{x: -1}]
    roots = w.solve([x-y], [x], assumptions="x>0")
    assert roots.conditions[0]  # y's admissible region is not silently discarded
    report = w.integrate(w.sqrt(y*y), x, assumptions="y>=0", report=True)
    assert report["value"] == x*y and report["assumptions"]
    report = w.integrate(1/x, x, report=True)
    assert any(w.truth(p, {x: 0}) is False for p in report["required_conditions"])


def test_full_simplify_profile_and_refinement_not_gated_by_size():
    report = w.full_simplify(w.sqrt(x*x), "element(x,reals)", report=True)
    assert report["profile"] == "full:400/96/auto+rules80"  # + the rule-move stage (simpsearch); patience "auto" (W6-11)
    assert report["value"] == w.abs(x)
    assert w.refine(w.log(x*y), "x>0 && y>0") == w.log(x)+w.log(y)


def test_nongeneric_solver_locus_is_rejected_not_reported_as_empty():
    from wolfsymb.errors import UnsupportedDomainError
    a = w.symbol("a")
    with pytest.raises(UnsupportedDomainError):
        w.solve([a*x], [x], assumptions="a=0")
    reply = Session().eval("Solve[a*x==0,x,Assumptions->a==0]")
    assert reply["error"]["code"] == "E_UNSUPPORTED_DOMAIN"


def test_definite_dummy_domain_is_not_overridden_by_scoped_assumptions():
    from wolfsymb.errors import UnsupportedDomainError
    with pytest.raises(UnsupportedDomainError):
        w.integrate(w.abs(x), x, 0, 1, assumptions="x<0")
    reply = Session().eval("Integrate[Abs[x],{x,0,1},Assumptions->x<0]")
    assert reply["error"]["code"] == "E_UNSUPPORTED_DOMAIN"
    assert w.integrate(w.sqrt(y*y), x, 0, 1, assumptions="y>0") == y


def test_threshold_mass_fixture_at_independent_points():
    m, s = w.symbols("m s")
    source = w.sqrt((s-4*m*m)**2)
    result = w.full_simplify(source, "m>0 && s>4*m^2")
    assert result == s-4*m*m
    # Direct real arithmetic is an independent oracle for the principal square root.
    for mass, invariant in [(Fraction(1), Fraction(5)), (Fraction(3,2), Fraction(10)),
                            (Fraction(2), Fraction(81,5))]:
        point = {m: w.number(mass), s: w.number(invariant)}
        expected = abs(invariant-4*mass*mass)
        assert w.substitute(result, point) == w.number(expected)
        assert abs(float(w.evaluate(w.substitute(source, point), backend="arb", digits=40).real)-float(expected)) < 1e-12
    # The opposite side must select the opposite root, not reuse a cached branch.
    assert w.expand(w.full_simplify(source, "m>0 && s<4*m^2") - (4*m*m-s)) == 0
