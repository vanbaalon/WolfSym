"use strict";
const test = require("node:test");
const assert = require("node:assert");
const lib = require("../lib.js");

const entry = {
  name: "integrate", summary: "Antiderivative.", example: "integrate(sin(x), x)", page: "integrate.md",
  usage: [["integrate(f, x)", "an antiderivative"], ["integrate(f, x, a, b)", "definite integral"]],
};

test("card has forms, summary, example block and link", () => {
  const md = lib.cardMarkdown(entry, "file:///docs/");
  assert.ok(md.includes("`integrate(f, x)`  \nan antiderivative"));
  assert.ok(md.includes("Antiderivative."));
  assert.ok(md.includes("```wolfsymb\nintegrate(sin(x), x)\n```"));
  assert.ok(md.includes("[Reference page](file:///docs/integrate.md)"));
  assert.ok(!lib.cardMarkdown(entry, "").includes("Reference page"));
  assert.ok(lib.cardMarkdown({ name: "plot", usage: [] }, "").includes("`plot`"));
});

test("wordAt finds identifiers", () => {
  assert.deepStrictEqual(lib.wordAt("y = integrate(x)", 6), { word: "integrate", start: 4, end: 13 });
  assert.strictEqual(lib.wordAt("y = 1", 4), null);
});

test("formParams splits top-level arguments", () => {
  assert.deepStrictEqual(lib.formParams("f(a, g(b, c), \"x,y\", n=2)"), ["a", "g(b, c)", "\"x,y\"", "n=2"]);
  assert.deepStrictEqual(lib.formParams("name"), []);
});

test("callContext: simple and nested calls", () => {
  const t = "y = integrate(sin(x), x, ";
  assert.deepStrictEqual(lib.callContext(t, t.length), { name: "integrate", start: 4, active: 2 });
  const u = "integrate(sin(x";
  assert.deepStrictEqual(lib.callContext(u, u.length), { name: "sin", start: 10, active: 0 });
  assert.strictEqual(lib.callContext("integrate(f, x)", 15), null);
});

test("callContext: strings, comments and lists", () => {
  const s = "plot(\"a, (b\", ";
  assert.strictEqual(lib.callContext(s, s.length).active, 1);
  const l = "solve({a, b, c}, ";
  assert.deepStrictEqual(lib.callContext(l, l.length), { name: "solve", start: 0, active: 1 });
  const inList = "solve({a, b";
  assert.deepStrictEqual(lib.callContext(inList, inList.length), { name: "solve", start: 0, active: 0 });
  const c = "f(1, # a ) , comment\n 2, ";
  assert.strictEqual(lib.callContext(c, c.length).active, 2);
  const b = "f(1, #| ), |# 2, ";
  assert.strictEqual(lib.callContext(b, b.length).active, 2);
  assert.strictEqual(lib.callContext("(1 + 2, ", 8), null);
  assert.strictEqual(lib.callContext("f(1) g(", 7).name, "g");
});

test("signatures pick the form that has enough parameters", () => {
  assert.strictEqual(lib.signatures(entry, 1).activeSignature, 0);
  const s = lib.signatures(entry, 2);
  assert.strictEqual(s.activeSignature, 1);
  assert.strictEqual(s.activeParameter, 2);
  assert.deepStrictEqual(s.signatures[1].parameters, ["f", "x", "a", "b"]);
});

test("parseCheck maps records to 0-based diagnostics", () => {
  const out = [
    JSON.stringify({ file: "a.ws", severity: "warning", code: "W_SPELL", message: "integrat is not defined", line: 2, column: 1, end_column: 9, hint: null, did_you_mean: ["integrate"] }),
    JSON.stringify({ file: "a.ws", severity: "error", code: "E_PARSE", message: "unexpected end", line: 3, column: 9, end_column: 10, hint: "close it", did_you_mean: [] }),
    "noise",
  ].join("\n");
  const d = lib.parseCheck(out);
  assert.strictEqual(d.length, 2);
  assert.deepStrictEqual([d[0].line, d[0].column, d[0].endColumn, d[0].severity], [1, 0, 8, "warning"]);
  assert.ok(d[0].message.includes("Did you mean: integrate?"));
  assert.deepStrictEqual([d[1].line, d[1].column, d[1].severity, d[1].code], [2, 8, "error", "E_PARSE"]);
  assert.ok(d[1].message.endsWith("close it"));
});

test("parseRun collects statements, failures and the summary", () => {
  const out = [
    JSON.stringify({ line: 1, statement: "x = 1", ok: true, output: "x = 1" }),
    JSON.stringify({ line: 2, statement: "diff(x, 5)", ok: false, output: "", error: { code: "E_SCRIPT", message: "bad", where: { line: 2 }, hint: null, did_you_mean: [] } }),
    JSON.stringify({ line: 3, statement: "foo(", ok: false, output: "", error: { code: "E_PARSE", message: "parse", where: { line: 4, column: 9 } } }),
    JSON.stringify({ summary: { statements: 3, errors: 2 } }),
  ].join("\n");
  const r = lib.parseRun(out, ["x = 1", "diff(x, 5)", "foo(", "print(x)"]);
  assert.strictEqual(r.statements.length, 3);
  assert.strictEqual(r.summary.errors, 2);
  assert.deepStrictEqual([r.failures[0].line, r.failures[0].column, r.failures[0].endColumn], [1, 0, 10]);
  assert.deepStrictEqual([r.failures[1].line, r.failures[1].column, r.failures[1].endColumn], [3, 8, 9]);
});
