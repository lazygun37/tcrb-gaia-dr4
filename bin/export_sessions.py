#!/usr/bin/env python
"""Export this project's Claude Code sessions to readable, self-contained HTML.

    python bin/export_sessions.py            # -> sessions/*.html + sessions/index.html
    python bin/export_sessions.py --src DIR  # read transcripts from another folder

Sessions listed in sessions/exclude.txt (one session id, or id prefix, per line; # comments) are skipped
and any old export of them is deleted.

Reads the raw transcripts Claude Code keeps in ~/.claude/projects/<project-slug>/*.jsonl and writes
one page per session: your prompts, Claude's replies, and every tool call with its (truncated) output
folded away. Hidden reasoning, system prompts and injected context (<system-reminder> etc.) are dropped.

Credentials are scrubbed: values in ~/.gaia_credentials and ~/.netrc, plus anything that looks like
password=..., api_key=..., Bearer ..., GitHub/Anthropic/AWS keys. Every redaction is listed in
sessions/_scrub_report.txt (git-ignored) so you can check it before committing. The scrub is a safety
net, not a guarantee: skim the report and the pages for anything else you would not want shared.
"""
from __future__ import annotations

import argparse
import datetime as dt
import html
import json
import re
from pathlib import Path

try:
    import markdown as _md

    _LIST_AFTER_PARA = re.compile(r"(?m)^((?![ \t]*(?:[-*+]|\d+\.)[ \t]).*\S.*)\n(?=[ \t]*(?:[-*+]|\d+\.)[ \t])")

    def md(text: str) -> str:
        # Python-Markdown needs a blank line before a list; chat Markdown usually omits it.
        parts = re.split(r"(```.*?```)", text, flags=re.S)
        text = "".join(pt if pt.startswith("```") else _LIST_AFTER_PARA.sub(r"\1\n\n", pt) for pt in parts)
        return _md.markdown(text, extensions=["fenced_code", "tables", "sane_lists"])
except ImportError:  # plain fallback
    def md(text: str) -> str:
        return f'<div class="pre">{html.escape(text)}</div>'

PROJECT = Path(__file__).resolve().parent.parent
TOOL_OUT_MAX = 3000   # characters of each tool result kept
TOOL_IN_MAX = 4000    # characters of each tool input kept
# Desktop-app bookkeeping (task list, wrap-up boxes, chapter marks): hidden from the export
HIDDEN_TOOL_PREFIXES = ("mcp__ccd_turn__", "mcp__ccd_session__mark_chapter", "ToolSearch")

# ----------------------------------------------------------------------------- scrubbing

SECRET_PATTERNS = [
    # key = value / key: value / "key": "value"
    re.compile(r"""(?i)((?:password|passwd|pwd|secret|token|api[_-]?key|apikey|access[_-]?key)["']?\s*[:=]\s*["']?)([^\s"',;)}\]]{6,})"""),
    re.compile(r"(?i)(bearer\s+)([A-Za-z0-9._~+/=-]{16,})"),
    re.compile(r"()(sk-ant-[A-Za-z0-9_-]{10,})"),
    re.compile(r"()(gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})"),
    re.compile(r"()(AKIA[0-9A-Z]{16})"),
    re.compile(r"()(xox[abpr]-[A-Za-z0-9-]{10,})"),
    # astroquery / requests login(user, password) with a literal password
    re.compile(r"""(login\(\s*(?:user(?:name)?\s*=\s*)?["'][^"']+["']\s*,\s*(?:password\s*=\s*)?["'])([^"']{4,})"""),
]
# Values that look like secrets but are just code/placeholders
PLACEHOLDERS = re.compile(r"(?i)^(`{3}\w*|your_\w+|none|null|true|false|\*+|x+|\.\.\.|<[^>]*>|\$\{?\w+\}?|os\.environ.*|getpass.*|input\(.*|self\.\w+|args\.\w+|cfg.*|config.*|password|secret|token)$")


def load_literal_secrets() -> list[str]:
    """Exact strings from local credential files, redacted wherever they appear."""
    vals: set[str] = set()
    home = Path.home()
    for name in (".gaia_credentials", ".netrc"):
        p = home / name
        if not p.is_file():
            continue
        for line in p.read_text(errors="replace").splitlines():
            for tok in re.split(r"[\s=:,]+", line.strip()):
                tok = tok.strip("'\"")
                # skip netrc keywords / hostnames; keep anything password-like
                if len(tok) >= 6 and tok.lower() not in {"machine", "login", "password", "default", "account"} and "." not in tok:
                    vals.add(tok)
    return sorted(vals, key=len, reverse=True)


class Scrubber:
    def __init__(self) -> None:
        self.literals = load_literal_secrets()
        self.hits: list[tuple[str, str, str]] = []  # (session, kind, masked context)
        self.session = ""

    def _note(self, kind: str, text: str, start: int, end: int, secret: str) -> None:
        ctx = text[max(0, start - 60):start] + "«REDACTED»" + text[end:end + 40]
        masked = (secret[:2] + "…" + f"({len(secret)} chars)") if len(secret) > 4 else "…"
        self.hits.append((self.session, f"{kind} {masked}", ctx.replace("\n", " ⏎ ")))

    def __call__(self, text: str) -> str:
        if not text:
            return text
        for lit in self.literals:
            idx = text.find(lit)
            while idx != -1:
                self._note("credential-file value", text, idx, idx + len(lit), lit)
                text = text[:idx] + "[REDACTED]" + text[idx + len(lit):]
                idx = text.find(lit)
        for pat in SECRET_PATTERNS:
            def repl(m: re.Match) -> str:
                val = m.group(2)
                if PLACEHOLDERS.match(val) or "REDACTED" in val:
                    return m.group(0)
                self._note("pattern", m.string, m.start(2), m.end(2), val)
                return m.group(1) + "[REDACTED]"
            text = pat.sub(repl, text)
        return text


# ----------------------------------------------------------------------------- parsing

INJECTED = re.compile(r"<(system-reminder|local-command-caveat|artifact-view-context)>.*?</\1>", re.S)
NOTIFICATION_TAGS = ("<task-notification>", "<cross-session-message>", "<agent-message>", "<event>",
                     "<side-sessions-event>", "<ci-monitor-event>")


def clip(s: str, n: int) -> str:
    return s if len(s) <= n else s[:n] + f"\n… [{len(s) - n:,} more characters cut]"


def result_text(content) -> str:
    if isinstance(content, str):
        return content
    out = []
    for b in content or []:
        if b.get("type") == "text":
            out.append(b.get("text", ""))
        elif b.get("type") == "image":
            out.append("[image]")
        else:
            out.append(f"[{b.get('type')}]")
    return "\n".join(out)


def tool_input_text(name: str, inp: dict) -> str:
    if name == "Bash":
        desc = inp.get("description")
        return (f"# {desc}\n" if desc else "") + inp.get("command", "")
    if name in ("Edit", "MultiEdit"):
        return f"{inp.get('file_path')}\n--- old\n{inp.get('old_string', '')}\n+++ new\n{inp.get('new_string', '')}"
    if name == "Write":
        return f"{inp.get('file_path')}\n{inp.get('content', '')}"
    if name == "Read":
        return inp.get("file_path", "") + (f"  (offset {inp['offset']})" if inp.get("offset") else "")
    if name == "Agent":
        return f"[{inp.get('subagent_type', 'agent')}] {inp.get('description', '')}\n\n{inp.get('prompt', '')}"
    return json.dumps(inp, indent=1, ensure_ascii=False)


def parse_session(path: Path, scrub: Scrubber) -> dict | None:
    scrub.session = path.stem
    title = None
    first_prompt = None
    events: list[dict] = []
    tool_names: dict[str, str] = {}
    t0 = t1 = None
    n_prompts = n_tools = 0

    for line in path.open(errors="replace"):
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        typ = r.get("type")
        if typ == "custom-title" and r.get("customTitle"):
            title = r["customTitle"]
        if typ not in ("user", "assistant") or r.get("isSidechain"):
            continue
        ts = r.get("timestamp")
        if ts:
            t0 = t0 or ts
            t1 = ts
        content = r.get("message", {}).get("content")
        blocks = [{"type": "text", "text": content}] if isinstance(content, str) else (content or [])

        for b in blocks:
            bt = b.get("type")
            if typ == "user" and bt == "text":
                text = INJECTED.sub("", b.get("text", "")).strip()
                if not text:
                    continue
                if r.get("isCompactSummary"):
                    events.append({"kind": "note", "label": "Context summary (conversation was compacted)", "text": scrub(text)})
                elif text.startswith("Base directory for this skill"):
                    events.append({"kind": "note", "label": "Skill instructions loaded", "text": scrub(clip(text, 1500))})
                elif r.get("isMeta") or text.startswith(NOTIFICATION_TAGS):
                    events.append({"kind": "note", "label": "Notification", "text": scrub(clip(text, 2000))})
                else:
                    n_prompts += 1
                    first_prompt = first_prompt or text
                    events.append({"kind": "user", "text": scrub(text), "ts": ts})
            elif typ == "user" and bt == "tool_result":
                name = tool_names.get(b.get("tool_use_id"), "tool")
                if name.startswith(HIDDEN_TOOL_PREFIXES):
                    continue
                txt = scrub(clip(result_text(b.get("content")), TOOL_OUT_MAX))
                events.append({"kind": "result", "name": name, "text": txt, "error": bool(b.get("is_error"))})
            elif typ == "assistant" and bt == "text" and b.get("text", "").strip():
                events.append({"kind": "assistant", "text": scrub(b["text"])})
            elif typ == "assistant" and bt == "tool_use":
                name = b.get("name", "?")
                tool_names[b.get("id")] = name
                if name.startswith(HIDDEN_TOOL_PREFIXES):
                    continue
                n_tools += 1
                inp = b.get("input") if isinstance(b.get("input"), dict) else {}
                events.append({"kind": "tool", "name": name, "text": scrub(clip(tool_input_text(name, inp), TOOL_IN_MAX))})
            # thinking / redacted_thinking / images: dropped

    if not n_prompts:
        return None
    if not title:
        title = re.sub(r"\s+", " ", first_prompt)[:80]
    n_sub = len(list((path.parent / path.stem / "subagents").glob("*.jsonl")))
    return {"id": path.stem, "title": title, "start": t0, "end": t1, "events": events,
            "n_prompts": n_prompts, "n_tools": n_tools, "n_subagents": n_sub}


# ----------------------------------------------------------------------------- rendering

CSS = """
:root{--bg:#fbfaf7;--fg:#1d1d1b;--mut:#6b6a66;--line:#e4e1da;--user:#eef3fb;--userb:#9db6dd;
--tool:#f4f2ec;--err:#b3261e;--accent:#a8502a;--code:#f1efe9}
@media (prefers-color-scheme:dark){:root{--bg:#1b1b1a;--fg:#e8e6e1;--mut:#9b9892;--line:#33322f;
--user:#1f2a3a;--userb:#3d5a85;--tool:#242320;--err:#f2b8b5;--accent:#e0906a;--code:#2a2926}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);
font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif}
main{max-width:860px;margin:0 auto;padding:24px 16px 80px}
h1{font-size:1.5rem;margin:.2em 0}a{color:var(--accent)}
.meta{color:var(--mut);font-size:.9rem;margin-bottom:24px}
.user{background:var(--user);border-left:3px solid var(--userb);padding:10px 14px;margin:28px 0 12px;
border-radius:6px;white-space:pre-wrap;overflow-wrap:anywhere}
.user .who,.who{font-size:.75rem;text-transform:uppercase;letter-spacing:.05em;color:var(--mut);
display:block;margin-bottom:4px;white-space:normal}
.assistant{margin:10px 0;overflow-wrap:anywhere}
.assistant pre,.pre,details pre{background:var(--code);padding:10px;border-radius:6px;overflow-x:auto;
font:12.5px/1.45 ui-monospace,SFMono-Regular,Menlo,monospace;white-space:pre-wrap;overflow-wrap:anywhere}
.assistant code{background:var(--code);padding:1px 4px;border-radius:3px;font-size:.9em}
.assistant pre code{padding:0;background:none}
.assistant table{border-collapse:collapse;display:block;overflow-x:auto}
.assistant td,.assistant th{border:1px solid var(--line);padding:3px 8px}
details{background:var(--tool);border:1px solid var(--line);border-radius:6px;margin:4px 0;font-size:.85rem}
details summary{cursor:pointer;padding:4px 10px;color:var(--mut)}
details pre{margin:0 8px 8px}details.err summary{color:var(--err)}
.toolbar{position:sticky;top:0;background:var(--bg);padding:8px 0;border-bottom:1px solid var(--line);
margin-bottom:12px;font-size:.85rem;z-index:1}
.toolbar button{font:inherit;background:none;border:1px solid var(--line);color:var(--fg);
border-radius:4px;padding:2px 8px;cursor:pointer}
table.idx{border-collapse:collapse;width:100%}table.idx td,table.idx th{text-align:left;
padding:8px 6px;border-bottom:1px solid var(--line);vertical-align:top}
table.idx td.n{color:var(--mut);white-space:nowrap;font-size:.9rem}
"""

JS = """
function setAll(open){document.querySelectorAll('details').forEach(d=>d.open=open)}
function onlyChat(on){document.querySelectorAll('details').forEach(d=>d.style.display=on?'none':'')}
"""


def fmt_ts(ts: str | None) -> str:
    if not ts:
        return "?"
    t = dt.datetime.fromisoformat(ts.replace("Z", "+00:00")).astimezone()
    return t.strftime("%Y-%m-%d %H:%M")


def render_session(s: dict) -> str:
    out = []
    for e in s["events"]:
        k = e["kind"]
        if k == "user":
            out.append(f'<div class="user"><span class="who">Christian · {fmt_ts(e["ts"])}</span>{html.escape(e["text"])}</div>')
        elif k == "assistant":
            out.append(f'<div class="assistant">{md(e["text"])}</div>')
        elif k == "tool":
            first = html.escape(e["text"].splitlines()[0][:110]) if e["text"] else ""
            out.append(f'<details><summary>{html.escape(e["name"])}: {first}</summary><pre>{html.escape(e["text"])}</pre></details>')
        elif k == "result":
            cls = ' class="err"' if e["error"] else ""
            label = "error" if e["error"] else "output"
            out.append(f'<details{cls}><summary>↳ {html.escape(e["name"])} {label}</summary><pre>{html.escape(e["text"])}</pre></details>')
        elif k == "note":
            out.append(f'<details><summary>{html.escape(e["label"])}</summary><pre>{html.escape(e["text"])}</pre></details>')
    sub = f" · {s['n_subagents']} subagents (their final reports are in the Agent outputs)" if s["n_subagents"] else ""
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(s['title'])}</title><style>{CSS}</style><script>{JS}</script></head><body><main>
<p><a href="index.html">← all sessions</a></p>
<h1>{html.escape(s['title'])}</h1>
<div class="meta">{fmt_ts(s['start'])} → {fmt_ts(s['end'])} · {s['n_prompts']} prompts · {s['n_tools']} tool calls{sub}<br>
Claude Code session <code>{s['id']}</code>. Tool inputs/outputs are truncated; hidden reasoning and system context are omitted; credentials are redacted.</div>
<div class="toolbar"><button onclick="setAll(true)">Expand all</button> <button onclick="setAll(false)">Collapse all</button>
<label><input type="checkbox" onchange="onlyChat(this.checked)"> Conversation only</label></div>
{''.join(out)}
</main></body></html>"""


def slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")[:60] or "session"


def render_index(sessions: list[dict]) -> str:
    rows = "".join(
        f'<tr><td class="n">{fmt_ts(s["start"])[:10]}</td><td><a href="{s["file"]}">{html.escape(s["title"])}</a></td>'
        f'<td class="n">{s["n_prompts"]} prompts · {s["n_tools"]} tools</td></tr>'
        for s in sessions)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>DR4 Claude sessions</title>
<style>{CSS}</style></head><body><main>
<h1>Gaia DR4 triples: Claude Code sessions</h1>
<div class="meta">Readable exports of the Claude Code sessions in this project, oldest first.
Regenerated {dt.datetime.now().strftime('%Y-%m-%d %H:%M')} by <code>bin/export_sessions.py</code>.</div>
<table class="idx">{rows}</table></main></body></html>"""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    default_src = Path.home() / ".claude" / "projects" / re.sub(r"[^A-Za-z0-9]", "-", str(PROJECT))
    ap.add_argument("--src", type=Path, default=default_src, help=f"transcript folder (default {default_src})")
    ap.add_argument("--out", type=Path, default=PROJECT / "sessions")
    args = ap.parse_args()

    args.out.mkdir(exist_ok=True)
    scrub = Scrubber()
    excl_file = args.out / "exclude.txt"
    excluded = [l.split("#")[0].strip() for l in excl_file.read_text().splitlines()] if excl_file.exists() else []
    excluded = [e for e in excluded if e]
    for old in args.out.glob("*.html"):
        old.unlink()  # rebuilt below; also drops pages of newly excluded sessions
    sessions = []
    for p in sorted(args.src.glob("*.jsonl")):
        if any(p.stem.startswith(e) for e in excluded):
            print(f"  (excluded {p.stem})")
            continue
        s = parse_session(p, scrub)
        if s:
            sessions.append(s)
    sessions.sort(key=lambda s: s["start"] or "")
    for s in sessions:
        s["file"] = f"{(s['start'] or '')[:10]}_{slug(s['title'])}.html"
        (args.out / s["file"]).write_text(render_session(s), encoding="utf-8")
        print(f"  {s['file']}  ({s['n_prompts']} prompts, {s['n_tools']} tool calls)")
    (args.out / "index.html").write_text(render_index(sessions), encoding="utf-8")

    report = args.out / "_scrub_report.txt"
    lines = [f"{len(scrub.hits)} redactions ({len(scrub.literals)} literal values loaded from credential files)\n"]
    lines += [f"[{sess[:8]}] {kind}\n    …{ctx}…" for sess, kind, ctx in scrub.hits]
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(sessions)} sessions -> {args.out}/   {len(scrub.hits)} redactions, see {report}")


if __name__ == "__main__":
    main()
