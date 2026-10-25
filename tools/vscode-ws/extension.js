"use strict";
// WolfSymb scripts (.ws): hover, completion, signature help, diagnostics and a run command.
// Plain CommonJS, no build step; the logic that needs no editor lives in lib.js.

const vscode = require("vscode");
const cp = require("child_process");
const fs = require("fs");
const os = require("os");
const path = require("path");
const lib = require("./lib.js");

const LANG = "wolfsymb";
let builtins = new Map();
let entries = [];
let checkDiagnostics, runDiagnostics, output;
const timers = new Map();
const pending = new Map();
let tempDir = null;

function loadData(context) {
  const file = path.join(context.extensionPath, "data", "builtins.json");
  try {
    entries = JSON.parse(fs.readFileSync(file, "utf8")).builtins;
  } catch (e) {
    entries = [];
  }
  builtins = lib.byName({ builtins: entries });
}

function workspaceRoot(uri) {
  const folder = (uri && vscode.workspace.getWorkspaceFolder(uri)) || (vscode.workspace.workspaceFolders || [])[0];
  return folder ? folder.uri.fsPath : null;
}

function pythonPath(uri) {
  const configured = vscode.workspace.getConfiguration("wolfsymb", uri).get("pythonPath") || "python3";
  if (configured === "python3") {
    const root = workspaceRoot(uri);
    if (root) {
      for (const rel of [path.join(".venv", "bin", "python"), path.join(".venv", "Scripts", "python.exe")]) {
        const candidate = path.join(root, rel);
        if (fs.existsSync(candidate)) return candidate;
      }
    }
  }
  return configured;
}

function referenceBase(uri) {
  const root = workspaceRoot(uri);
  if (!root) return "";
  const dir = path.join(root, "docs_external", "reference");
  return fs.existsSync(dir) ? vscode.Uri.file(dir).toString() + "/" : "";
}

function card(entry, uri) {
  const md = new vscode.MarkdownString(lib.cardMarkdown(entry, referenceBase(uri)));
  md.isTrusted = false;
  return md;
}

// ------------------------------------------------------------------ hover, completion, signature help

function provideHover(document, position) {
  const w = lib.wordAt(document.lineAt(position.line).text, position.character);
  const entry = w && builtins.get(w.word);
  if (!entry) return null;
  const range = new vscode.Range(position.line, w.start, position.line, w.end);
  return new vscode.Hover(card(entry, document.uri), range);
}

function provideCompletions(document) {
  return entries.filter((e) => /^[A-Za-z]/.test(e.name)).map((e) => {   // operators have no call syntax
    const item = new vscode.CompletionItem(e.name, vscode.CompletionItemKind.Function);
    item.detail = e.summary;
    item.documentation = card(e, document.uri);
    item.insertText = new vscode.SnippetString(e.name + "($1)");
    return item;
  });
}

function provideSignature(document, position) {
  const text = document.getText();
  const ctx = lib.callContext(text, document.offsetAt(position));
  const entry = ctx && builtins.get(ctx.name);
  if (!entry || !entry.usage || !entry.usage.length) return null;
  const data = lib.signatures(entry, ctx.active);
  const help = new vscode.SignatureHelp();
  help.signatures = data.signatures.map((s) => {
    const info = new vscode.SignatureInformation(s.label, s.documentation);
    info.parameters = s.parameters.map((p) => new vscode.ParameterInformation(p));
    return info;
  });
  help.activeSignature = data.activeSignature;
  help.activeParameter = data.activeParameter;
  return help;
}

// ------------------------------------------------------------------ diagnostics

function errorTarget(code, uri) {
  const root = workspaceRoot(uri);
  if (!root) return undefined;
  const file = path.join(root, "docs_external", "errors", code + ".md");
  return fs.existsSync(file) ? vscode.Uri.file(file) : undefined;
}

function toDiagnostic(d, uri) {
  const range = new vscode.Range(d.line, d.column, d.line, d.endColumn);
  const diag = new vscode.Diagnostic(range, d.message,
    d.severity === "error" ? vscode.DiagnosticSeverity.Error : vscode.DiagnosticSeverity.Warning);
  diag.source = "wolfsymb";
  const target = d.code ? errorTarget(d.code, uri) : undefined;
  diag.code = target ? { value: d.code, target } : d.code;
  return diag;
}

function runPython(document, args, callback) {
  const cwd = path.dirname(document.uri.fsPath || os.tmpdir());
  return cp.execFile(pythonPath(document.uri), ["-m", "wolfsymb", ...args], { cwd: fs.existsSync(cwd) ? cwd : os.tmpdir(), maxBuffer: 64 * 1024 * 1024 },
    (error, stdout, stderr) => callback(error, stdout, stderr));
}

function checkDocument(document) {
  if (document.languageId !== LANG) return;
  const key = document.uri.toString();
  if (pending.has(key)) pending.get(key).kill();
  if (!tempDir) tempDir = fs.mkdtempSync(path.join(os.tmpdir(), "wolfsymb-ws-"));
  const name = path.join(tempDir, String(Math.abs(hash(key))) + ".ws");
  fs.writeFileSync(name, document.getText());
  const lines = document.getText().split(/\r?\n/);
  const child = runPython(document, ["check", "--json", name], (error, stdout, stderr) => {
    if (pending.get(key) === child) pending.delete(key);
    if (child.killed) return;
    const parsed = lib.parseCheck(stdout);
    if (error && !parsed.length && error.code !== 1) {
      checkDiagnostics.set(document.uri, []);
      output.appendLine("check failed: " + (stderr || error.message).trim());
      return;
    }
    checkDiagnostics.set(document.uri, parsed.map((d) => toDiagnostic(clampLine(d, lines), document.uri)));
  });
  pending.set(key, child);
}

function clampLine(d, lines) {
  const line = Math.min(d.line, Math.max(0, lines.length - 1));
  const length = (lines[line] || "").length;
  const column = Math.min(d.column, length);
  return Object.assign({}, d, { line, column, endColumn: Math.max(column, Math.min(d.endColumn, Math.max(length, column + 1))) });
}

function hash(s) {
  let h = 0;
  for (let i = 0; i < s.length; i++) h = (h * 31 + s.charCodeAt(i)) | 0;
  return h;
}

function scheduleCheck(document) {
  if (document.languageId !== LANG) return;
  const key = document.uri.toString();
  clearTimeout(timers.get(key));
  timers.set(key, setTimeout(() => { timers.delete(key); checkDocument(document); }, 600));
}

// ------------------------------------------------------------------ run command

async function runScript() {
  const editor = vscode.window.activeTextEditor;
  if (!editor || editor.document.languageId !== LANG) {
    vscode.window.showInformationMessage("WolfSymb: open a .ws script to run it.");
    return;
  }
  const document = editor.document;
  if (document.isUntitled) {
    vscode.window.showInformationMessage("WolfSymb: save the script first.");
    return;
  }
  if (!(await document.save())) return;
  output.clear();
  output.show(true);
  output.appendLine("$ wolfsymb run --json " + document.uri.fsPath);
  const lines = document.getText().split(/\r?\n/);
  runPython(document, ["run", "--json", document.uri.fsPath], (error, stdout, stderr) => {
    const result = lib.parseRun(stdout, lines);
    for (const s of result.statements) {
      output.appendLine((s.ok ? "" : "FAILED ") + "line " + s.line + ": " + s.statement);
      if (s.output) output.appendLine(s.output);
      for (const m of s.messages || []) output.appendLine("  message: " + (typeof m === "string" ? m : JSON.stringify(m)));
      if (!s.ok && s.error) output.appendLine("  " + s.error.code + ": " + s.error.message);
    }
    if (stderr && stderr.trim()) output.appendLine(stderr.trim());
    if (!result.statements.length && error) output.appendLine("run failed: " + error.message);
    if (result.summary) output.appendLine("summary: " + JSON.stringify(result.summary));
    runDiagnostics.set(document.uri, result.failures.map((d) => toDiagnostic(clampLine(d, lines), document.uri)));
  });
}

// ------------------------------------------------------------------ activation

function activate(context) {
  loadData(context);
  checkDiagnostics = vscode.languages.createDiagnosticCollection("wolfsymb");
  runDiagnostics = vscode.languages.createDiagnosticCollection("wolfsymb-run");
  output = vscode.window.createOutputChannel("WolfSymb");
  const sel = { language: LANG };
  const sub = context.subscriptions;
  sub.push(checkDiagnostics, runDiagnostics, output);
  sub.push(vscode.languages.registerHoverProvider(sel, { provideHover }));
  sub.push(vscode.languages.registerCompletionItemProvider(sel, { provideCompletionItems: provideCompletions }));
  sub.push(vscode.languages.registerSignatureHelpProvider(sel, { provideSignatureHelp: provideSignature }, "(", ","));
  sub.push(vscode.commands.registerCommand("wolfsymb.run", runScript));
  sub.push(vscode.workspace.onDidOpenTextDocument(checkDocument));
  sub.push(vscode.workspace.onDidSaveTextDocument(checkDocument));
  sub.push(vscode.workspace.onDidChangeTextDocument((e) => {
    runDiagnostics.delete(e.document.uri);
    if (vscode.workspace.getConfiguration("wolfsymb", e.document.uri).get("checkOnType")) scheduleCheck(e.document);
  }));
  sub.push(vscode.workspace.onDidCloseTextDocument((doc) => {
    checkDiagnostics.delete(doc.uri);
    runDiagnostics.delete(doc.uri);
  }));
  vscode.workspace.textDocuments.forEach(checkDocument);
}

function deactivate() {
  for (const child of pending.values()) child.kill();
  for (const t of timers.values()) clearTimeout(t);
  if (tempDir) {
    try { fs.rmSync(tempDir, { recursive: true, force: true }); } catch (e) { /* best effort */ }
  }
}

module.exports = { activate, deactivate };
