"use strict";
// Pure logic of the WolfSymb extension (no vscode import, testable with plain node).

const IDENT = /[A-Za-z][A-Za-z0-9]*/g;

// The identifier under (or touching) a column of one line; null when there is none.
function wordAt(line, col) {
  IDENT.lastIndex = 0;
  let m;
  while ((m = IDENT.exec(line)) !== null) {
    if (col >= m.index && col <= m.index + m[0].length) return { word: m[0], start: m.index, end: m.index + m[0].length };
    if (m.index > col) break;
  }
  return null;
}

function byName(data) {
  const map = new Map();
  for (const b of data.builtins) map.set(b.name, b);
  return map;
}

// Markdown card of a builtin: usage forms with meanings, summary, example, reference link.
// `base` is the URL of the reference folder (with a trailing slash) or empty for no link.
function cardMarkdown(entry, base) {
  const parts = [];
  if (entry.usage && entry.usage.length) {
    parts.push(entry.usage.map(([form, meaning]) => "`" + form + "`  \n" + meaning).join("\n\n"));
  } else {
    parts.push("`" + entry.name + "`");
  }
  if (entry.summary) parts.push(entry.summary);
  if (entry.example) parts.push("```wolfsymb\n" + entry.example + "\n```");
  if (entry.page && base) parts.push("[Reference page](" + base + entry.page + ")");
  return parts.join("\n\n");
}

// The arguments of a usage form "f(a, b=1)" as labels: ["a", "b=1"]; [] when it has no call syntax.
function formParams(form) {
  const open = form.indexOf("(");
  const close = form.lastIndexOf(")");
  if (open < 0 || close < open) return [];
  const out = [];
  let depth = 0, cur = "", quote = false;
  for (const ch of form.slice(open + 1, close)) {
    if (quote) { cur += ch; if (ch === "\"") quote = false; continue; }
    if (ch === "\"") { quote = true; cur += ch; continue; }
    if ("([{".includes(ch)) depth++;
    if (")]}".includes(ch)) depth--;
    if (ch === "," && depth === 0) { out.push(cur.trim()); cur = ""; } else cur += ch;
  }
  if (cur.trim()) out.push(cur.trim());
  return out;
}

// The innermost unclosed call around `offset` of `text`: {name, start, active} where start is the
// offset of the name and active the index of the argument (top-level commas of that call); null outside calls.
// Strings, comments (# line, #| block |#) and nested lists/groups are skipped correctly.
function callContext(text, offset) {
  const stack = [];
  const n = Math.min(offset, text.length);
  let i = 0;
  while (i < n) {
    const ch = text[i];
    if (ch === "\"") {
      i++;
      while (i < n && text[i] !== "\"") i += text[i] === "\\" ? 2 : 1;
      i++;
      continue;
    }
    if (ch === "#") {
      if (text[i + 1] === "|") {
        const end = text.indexOf("|#", i + 2);
        i = end < 0 ? n : end + 2;
      } else {
        while (i < n && text[i] !== "\n") i++;
      }
      continue;
    }
    if (ch === "(" || ch === "[" || ch === "{") {
      let name = null, start = -1;
      if (ch !== "{") {
        let j = i;
        while (j > 0 && /[A-Za-z0-9]/.test(text[j - 1])) j--;
        if (j < i && /[A-Za-z]/.test(text[j])) { name = text.slice(j, i); start = j; }
      }
      stack.push({ ch, name, start, commas: 0 });
    } else if (ch === ")" || ch === "]" || ch === "}") {
      const want = ch === ")" ? "(" : ch === "]" ? "[" : "{";
      if (stack.length && stack[stack.length - 1].ch === want) stack.pop();
    } else if (ch === "," && stack.length) {
      stack[stack.length - 1].commas++;
    }
    i++;
  }
  for (let k = stack.length - 1; k >= 0; k--) {
    if (stack[k].name) return { name: stack[k].name, start: stack[k].start, active: stack[k].commas };
  }
  return null;
}

// Signature help data for a call context: forms with labels and parameter labels, and which form to show.
function signatures(entry, active) {
  const sigs = (entry.usage || []).map(([form, meaning]) => ({ label: form, documentation: meaning, parameters: formParams(form) }));
  let current = 0;
  for (let k = 0; k < sigs.length; k++) {
    if (sigs[k].parameters.length > active) { current = k; break; }
  }
  return { signatures: sigs, activeSignature: current, activeParameter: active };
}

// Plain diagnostic from a check record (1-based line/column; end_column exclusive) with 0-based fields.
function fromCheck(rec) {
  const line = Math.max(0, (rec.line || 1) - 1);
  const col = Math.max(0, (rec.column || 1) - 1);
  const end = rec.end_column ? Math.max(col + 1, rec.end_column - 1) : col + 1;
  return { line, column: col, endColumn: end, severity: rec.severity === "error" ? "error" : "warning", code: rec.code, message: composeMessage(rec) };
}

function composeMessage(rec) {
  let msg = rec.message || "";
  if (rec.hint) msg += "\n" + rec.hint;
  if (rec.did_you_mean && rec.did_you_mean.length && !msg.includes("did you mean")) msg += "\nDid you mean: " + rec.did_you_mean.join(", ") + "?";
  return msg;
}

function jsonLines(stdout) {
  const out = [];
  for (const raw of String(stdout).split("\n")) {
    const s = raw.trim();
    if (!s || s[0] !== "{") continue;
    try { out.push(JSON.parse(s)); } catch (e) { /* not a record */ }
  }
  return out;
}

// Output of `wolfsymb check --json`: plain diagnostics.
function parseCheck(stdout) {
  return jsonLines(stdout).filter((r) => r.code && r.line).map(fromCheck);
}

// Output of `wolfsymb run --json`: {statements: [{line, statement, ok, output, messages}], failures: [diagnostic], summary}.
function parseRun(stdout, lines) {
  const statements = [], failures = [];
  let summary = null;
  for (const r of jsonLines(stdout)) {
    if (r.summary) { summary = r.summary; continue; }
    if (r.line === undefined) continue;
    statements.push(r);
    if (r.ok === false && r.error) {
      const w = r.error.where || {};
      const line = Math.max(0, (w.line || r.line) - 1);
      const column = Math.max(0, (w.column || 1) - 1);
      const text = lines && lines[line] !== undefined ? lines[line] : "";
      failures.push({ line, column, endColumn: w.column ? column + 1 : Math.max(column + 1, text.length),
                      severity: "error", code: r.error.code, message: composeMessage(r.error) });
    }
  }
  return { statements, failures, summary };
}

module.exports = { wordAt, byName, cardMarkdown, formParams, callContext, signatures, parseCheck, parseRun, fromCheck, composeMessage };
