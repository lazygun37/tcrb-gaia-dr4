#!/usr/bin/env python
"""Build a foldable, single-page transcript of the Claude Code sessions behind the T CrB project.

    python tcrb_paper/transcript/build_transcript.py            # -> tcrb_paper/transcript/tcrb_transcript.html

Each exchange (one prompt by Christian and everything Claude did in response) is one row: the prompt, then a
one-line summary of the response, which unfolds into the full response; tool calls are folded again inside it.
Minor exchanges (pushes, accidental denials, permission prompts, ...) are hidden unless "show minor" is ticked.

One-line summaries and the minor flags come from turns.json (written by hand or by Claude; keyed by
"<session prefix>:<turn index>"). Where an entry is missing, the summary falls back to the recap of the turn's
wrap-up box, or else to the first sentence of Claude's last message in that turn.

Parsing, Markdown rendering and credential scrubbing are shared with bin/export_sessions.py.
"""
from __future__ import annotations

import argparse
import datetime as dt
import html
import importlib.util
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent.parent
_spec = importlib.util.spec_from_file_location("export_sessions", PROJECT / "bin/export_sessions.py")
ES = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ES)
import sys  # noqa: E402
sys.path.insert(0, str(HERE))
import redact as RD  # noqa: E402

SRC = Path.home() / ".claude/projects" / re.sub(r"[^A-Za-z0-9]", "-", str(PROJECT))
SESSIONS = [  # (id prefix, short label), in the order shown
    ("ee198f6e", "Part 1 · From the Day-0 result to the co-author draft"),
    ("829b76fd", "Side thread · Emission lines in the RVS spectra"),
    ("519f49df", "Part 2 · Co-author review and revision"),
]
# Release scope (pre-release review, 9 Dec 2026): the transcript ends when the paper text was final; later
# exchanges were about preparing the release itself. In the side thread only the T CrB exchange is kept; the
# others survey the project's other targets.
CUTOFF = {"519f49df": 143}
KEEP_ONLY = {"829b76fd": {2}}
TOOL_OUT_MAX, TOOL_IN_MAX = 2000, 3000
MIDTURN = re.compile(r"The user sent a new message while you were working:\n(.*?)\n\nThis is how Claude Code surfaces", re.S)
AUTO_PREFIX = "The context window filled up while you were working"
MINOR_RE = re.compile(r"(?i)^\s*(\[request interrupted.*|sorry,? (i|meant).*(deny|denied|allow|accept|hit).*|"
                      r"(yes,? )?(push|commit)( it| both| to \w+)?[.!]?|did you push\??|push to (overleaf|github)\.?)\s*$")


def fmt_ts(ts):
    return ES.fmt_ts(ts)


def parse(path: Path, scrub) -> list[dict]:
    """Split a session into turns: [{prompt, ts, midturn, events, recap, chapters}]."""
    scrub.session = path.stem
    _scrub = scrub
    scrub = lambda t: RD.redact(_scrub(t))  # noqa: E731
    turns: list[dict] = []
    pre: list[dict] = []          # events before the first prompt (e.g. a compaction summary)
    tool_names: dict[str, str] = {}
    tool_calls: dict[str, str] = {}

    def cur():
        return turns[-1]["events"] if turns else pre

    def new_turn(text, ts, midturn=False):
        turns.append({"prompt": scrub(text), "ts": ts, "midturn": midturn, "events": [], "recap": None,
                      "chapters": [], "n_tools": 0})

    for line in path.open(errors="replace"):
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        typ = r.get("type")
        if typ not in ("user", "assistant") or r.get("isSidechain"):
            continue
        ts = r.get("timestamp")
        content = r.get("message", {}).get("content")
        blocks = [{"type": "text", "text": content}] if isinstance(content, str) else (content or [])
        for b in blocks:
            bt = b.get("type")
            if typ == "user" and bt == "text":
                raw = b.get("text", "")
                mids = MIDTURN.findall(raw)
                if mids:
                    for m in mids:
                        new_turn(m.strip(), ts, midturn=True)
                    continue
                text = ES.INJECTED.sub("", raw).strip()
                if not text:
                    continue
                if r.get("isCompactSummary"):
                    cur().append({"kind": "compact", "text": scrub(text)})
                elif text.startswith("Base directory for this skill"):
                    cur().append({"kind": "note", "label": "Skill instructions loaded", "text": scrub(ES.clip(text, 1500))})
                elif r.get("isMeta") or text.startswith(ES.NOTIFICATION_TAGS) or text.startswith("<"):
                    continue  # harness notifications (background tasks, subagents): not part of the record
                else:
                    text = re.sub(r'<pasted_content[^>]*>', '[pasted text:] ', text).replace('</pasted_content>', '')
                    new_turn(text, ts)
                    if text.startswith(AUTO_PREFIX):
                        turns[-1]["auto"] = True
            elif typ == "user" and bt == "tool_result":
                name = tool_names.get(b.get("tool_use_id"), "tool")
                if name.startswith(ES.HIDDEN_TOOL_PREFIXES):
                    continue
                tid = b.get("tool_use_id")
                raw = RD.release_output(name, tool_calls.get(tid, ""), ES.result_text(b.get("content")))
                txt = scrub(ES.clip(raw, TOOL_OUT_MAX))
                cur().append({"kind": "result", "name": name, "text": txt, "error": bool(b.get("is_error")), "for": tid})
            elif typ == "assistant" and bt == "text" and b.get("text", "").strip():
                cur().append({"kind": "assistant", "text": scrub(b["text"])})
            elif typ == "assistant" and bt == "tool_use":
                name = b.get("name", "?")
                tool_names[b.get("id")] = name
                inp = b.get("input") if isinstance(b.get("input"), dict) else {}
                if name == "mcp__ccd_turn__wrap_up" and turns:
                    turns[-1]["recap"] = scrub(inp.get("recap", "")) or turns[-1]["recap"]
                if name == "mcp__ccd_session__mark_chapter" and turns:
                    turns[-1]["chapters"].append(inp.get("title", ""))
                if name.startswith(ES.HIDDEN_TOOL_PREFIXES):
                    continue
                if turns:
                    turns[-1]["n_tools"] += 1
                call = ES.tool_input_text(name, inp)
                tool_calls[b.get("id")] = call
                if len({m.group(0) for m in RD.OTHER_TARGETS.finditer(call)}) >= 2:
                    call = "[input omitted from this release: it concerns other targets of the project]"
                cur().append({"kind": "tool", "name": name, "id": b.get("id"),
                              "text": scrub(ES.clip(call, TOOL_IN_MAX))})
    if pre and turns:
        turns[0]["events"] = pre + turns[0]["events"]
    return turns


def first_sentence(text: str, n=220) -> str:
    t = re.sub(r"[*_`#>]", "", text).strip()
    t = re.sub(r"\s+", " ", t)
    m = re.match(r"(.{20,}?[.!?])(\s|$)", t)
    s = m.group(1) if m else t
    return s if len(s) <= n else s[:n].rsplit(" ", 1)[0] + "…"


def render_events(events) -> str:
    """Claude's messages in full; each run of consecutive tool calls folded into one block."""
    out, run = [], []

    def flush():
        if run:
            n = sum(1 for e in run if e["kind"] == "tool")
            label = f'{n} tool call{"s" * (n != 1)}' if n else "notes"
            out.append(f'<details class="tool tools"><summary>⚙ {label}</summary>{_render(run)}</details>')
            run.clear()

    for e in events:
        if e["kind"] in ("tool", "result", "note"):
            run.append(e)
        else:
            flush()
            out.append(_render([e]))
    flush()
    return "".join(out)


def _render(events) -> str:
    """Each tool call is shown with its own output (matched by id), even when several calls ran in parallel."""
    out = []
    results = {e.get("for"): e for e in events if e["kind"] == "result" and e.get("for")}
    used = set()
    for e in events:
        k = e["kind"]
        if k == "assistant":
            out.append(f'<div class="assistant">{ES.md(e["text"])}</div>')
        elif k == "tool":
            first = html.escape(e["text"].splitlines()[0][:110]) if e["text"] else ""
            r = results.get(e.get("id"))
            body = f'<pre>{html.escape(e["text"])}</pre>'
            if r is not None:
                used.add(id(r))
                lab = "error" if r["error"] else "output"
                body += (f'<div class="outlab{" err" * r["error"]}">↳ {lab}</div><pre>{html.escape(r["text"])}</pre>')
            out.append(f'<details class="tool"><summary>{html.escape(e["name"])}: {first}</summary>{body}</details>')
        elif k == "result" and id(e) in used:
            continue
        elif k == "result":
            cls = "tool err" if e["error"] else "tool"
            out.append(f'<details class="{cls}"><summary>↳ {html.escape(e["name"])} {"error" if e["error"] else "output"}</summary><pre>{html.escape(e["text"])}</pre></details>')
        elif k == "note":
            out.append(f'<details class="tool"><summary>{html.escape(e["label"])}</summary><pre>{html.escape(e["text"])}</pre></details>')
        elif k == "compact":
            out.append('<details class="compact"><summary>⟲ Context limit reached: the conversation was compacted. '
                       'Claude continued from this summary (click to read it).</summary>'
                       f'<div class="assistant">{ES.md(e["text"])}</div></details>')
    return "".join(out)


CSS = ES.CSS + """
main{max-width:920px}
.intro{background:var(--tool);border:1px solid var(--line);border-radius:8px;padding:12px 16px;margin:12px 0 20px}
.intro p{margin:.5em 0}
h2.part{font-size:1.2rem;margin:40px 0 6px;padding-top:8px;border-top:2px solid var(--line)}
h3.chap{font-size:.95rem;margin:26px 0 6px;color:var(--accent);text-transform:uppercase;letter-spacing:.04em}
.turn{border-bottom:1px solid var(--line);padding:8px 0}
.turn .row{display:flex;gap:10px;align-items:baseline}
.turn .ts{color:var(--mut);font-size:.78rem;white-space:nowrap;min-width:5.6em}
.turn .prompt{flex:1;background:var(--user);border-left:3px solid var(--userb);border-radius:5px;padding:4px 10px;
white-space:pre-wrap;overflow-wrap:anywhere;cursor:pointer}
.turn .prompt.clamp{display:-webkit-box;-webkit-line-clamp:3;-webkit-box-orient:vertical;overflow:hidden}
.turn .mid{font-size:.72rem;color:var(--mut);margin-left:4px}
details.resp{background:none;border:none;margin:4px 0 0 6.2em;font-size:inherit}
details.resp>summary{color:var(--fg);padding:2px 0;list-style:none}
details.resp>summary::before{content:"▸ ";color:var(--accent)}
details.resp[open]>summary::before{content:"▾ "}
details.resp>summary .n{color:var(--mut);font-size:.8rem}
details.resp .body{border-left:2px solid var(--line);padding-left:12px;margin-top:6px}
details.compact{margin:10px 0;border-color:var(--accent)}
.turn.minor{display:none}
body.showminor .turn.minor{display:block;opacity:.75}
.stub{color:var(--mut);font-size:.78rem;margin:2px 0 2px 6.2em;cursor:pointer}
body.showminor .stub{display:none}
body.notools details.tools{display:none}
details.tools>details{margin:4px 8px}
nav.toc{font-size:.85rem;columns:2;margin:8px 0 0}
.omitted{color:var(--mut);font-style:italic;font-size:.88rem;margin:10px 0 10px 6.2em}
details.resp .omitted{margin-left:0}
.outlab{font-size:.75rem;color:var(--mut);margin:0 8px}.outlab.err{color:var(--err)}
nav.toc a{display:block;text-decoration:none}
@media (max-width:640px){details.resp,.stub{margin-left:0}.turn .row{flex-direction:column;gap:2px}nav.toc{columns:1}}
"""

JS = """
function setAll(open){document.querySelectorAll('details.resp').forEach(d=>d.open=open)}
document.addEventListener('click',e=>{const p=e.target.closest('.prompt');if(p)p.classList.toggle('clamp');
 const s=e.target.closest('.stub');if(s){document.body.classList.add('showminor');document.getElementById('cb-minor').checked=true}});
"""

INTRO = """<div class="intro">
<p><b>What this is.</b> The complete record of the Claude Code sessions in which the T CrB paper
(<i>The orbit of the recurrent nova T Coronae Borealis as seen by Gaia and analysed with Claude</i>) was produced: every prompt by
Christian Knigge (CK), and everything Claude did in response, including the code it ran. Each row shows a prompt
and a one-line summary of the response; click the summary to unfold the full response (tool calls are folded again
inside it), and click a long prompt to see all of it. Exchanges marked as minor (pushes, commits, accidentally
denied permissions and the like) are hidden unless you tick <i>show minor exchanges</i>.</p>
<p><b>Where it came from.</b> The T CrB analysis grew out of a wider project, started on 25 November 2026, on what
Gaia DR4 can do for compact binaries (hidden tertiaries, photocentre orbits and variability-induced motion). In
preparation for the release we set up a "Day 0" pipeline that would analyse, as soon as the data appeared, twelve
systems likely to give quick, high-impact results. T CrB was one of them, and its DR4 epoch astrometry showed the
orbit at once. The sessions below start from that point. The earlier sessions of the wider project are not included
here.</p>
<p><b>What is left out.</b> The record ends when the text of the paper was final; the later exchanges, about
preparing this release, are not included. Before release the transcript was reviewed for material that should not
be published, and the following were removed, always with a visible marker and never by changing anyone's wording:
results for the project's other targets (including most of a side thread on RVS emission lines), e-mail addresses,
private identifiers (the Overleaf project, private links, collaborators' account names, local paths), the codes of
individual AAVSO observers, one remark about a co-author, and the names of other projects. Text from published
papers and web pages that Claude read is cut to a few hundred characters.</p>
<p><b>Caveats.</b> Tool inputs and outputs are truncated; Claude's hidden reasoning, system prompts and injected
context are omitted; credentials are redacted. Subagents (independent Claude instances Claude started for side tasks)
appear only through the reports they returned. When a session reached the model's context limit, the conversation
was compacted and Claude continued from a summary; these points are marked ⟲. The one-line summaries were written
by Claude.</p>
</div>"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=HERE / "tcrb_transcript.html")
    ap.add_argument("--dump", type=Path, help="also write a compact JSON digest of every turn (for writing summaries)")
    a = ap.parse_args()
    meta = json.loads((HERE / "turns.json").read_text()) if (HERE / "turns.json").exists() else {}
    scrub = ES.Scrubber()
    parts, digest, toc = [], [], []
    n_all = n_minor = 0
    parsed = {sid: parse(next(SRC.glob(f"{sid}*.jsonl")), scrub) for sid, _ in SESSIONS}
    keep = {sid: list(range(len(t))) for sid, t in parsed.items()}
    for j, (sj, _) in enumerate(SESSIONS):          # later session sj forked from earlier session si?
        for si, _ in SESSIONS[:j]:
            seen = {(t["ts"], t["prompt"]): k for k, t in enumerate(parsed[si])}
            shared = [k for k, t in enumerate(parsed[sj]) if (t["ts"], t["prompt"]) in seen]
            if not shared:
                continue
            last_j = max(shared)
            fork_i = seen[(parsed[sj][last_j]["ts"], parsed[sj][last_j]["prompt"])]
            keep[si] = [k for k in keep[si] if k <= fork_i]      # turns after the fork point were rewound
            carried = [e for k in range(last_j + 1) for e in parsed[sj][k]["events"] if e["kind"] == "compact"]
            keep[sj] = [k for k in keep[sj] if k > last_j]
            if keep[sj] and carried:
                parsed[sj][keep[sj][0]]["events"][:0] = carried
            print(f"  {sj} forked from {si} after its turn {fork_i}; dropped {last_j + 1} copied turns")
    omitted = {}
    for sid in keep:
        if sid in CUTOFF:
            keep[sid] = [k for k in keep[sid] if k <= CUTOFF[sid]]
        if sid in KEEP_ONLY:
            omitted[sid] = len([k for k in keep[sid] if k not in KEEP_ONLY[sid]])
            keep[sid] = [k for k in keep[sid] if k in KEEP_ONLY[sid]]
    for sid, label in SESSIONS:
        path = next(SRC.glob(f"{sid}*.jsonl"))
        turns = parsed[sid]
        pid = f"part-{sid}"
        toc.append(f'<a href="#{pid}"><b>{html.escape(label)}</b></a>')
        rows = [f'<h2 class="part" id="{pid}">{html.escape(label)}</h2>'
                f'<div class="meta">{fmt_ts(turns[0]["ts"])} → {fmt_ts(turns[-1]["ts"])} · {len(turns)} exchanges · '
                f'session <code>{path.stem}</code></div>']
        hidden = 0
        shown = [turns[k] for k in keep[sid]]
        if omitted.get(sid):
            rows.append(f'<div class="omitted">[{omitted[sid]} exchanges of this session are omitted from this release: '
                        'they survey emission lines in the RVS spectra of the project\'s other targets. The exchange '
                        'shown is the one about T CrB.]</div>')
        rows[0] = rows[0].replace(f"{len(turns)} exchanges", f"{len(shown)} exchanges")
        rows[0] = rows[0].replace(fmt_ts(turns[0]["ts"]), fmt_ts(shown[0]["ts"]))
        for i in keep[sid]:
            t = turns[i]
            key = f"{sid}:{i}"
            m = meta.get(key, {})
            last = next((e["text"] for e in reversed(t["events"]) if e["kind"] == "assistant"), "")
            summ = RD.redact(m.get("summary") or t["recap"] or (first_sentence(last) if last else "(no reply text)"))
            minor = m.get("minor", bool(MINOR_RE.match(t["prompt"])))
            for c in m.get("chapters", t["chapters"]):
                cid = f"c-{sid}-{i}-{len(toc)}"
                toc.append(f'<a href="#{cid}">{html.escape(c)}</a>')
                if hidden:
                    rows.append(f'<div class="stub">· {hidden} minor exchange{"s" * (hidden > 1)} hidden ·</div>')
                    hidden = 0
                rows.append(f'<h3 class="chap" id="{cid}">{html.escape(c)}</h3>')
            if minor:
                hidden += 1
                n_minor += 1
            elif hidden:
                rows.append(f'<div class="stub">· {hidden} minor exchange{"s" * (hidden > 1)} hidden ·</div>')
                hidden = 0
            n_all += 1
            mid = '<span class="mid">(sent while Claude was working)</span>' if t["midturn"] else ""
            if t.get("auto"):
                minor = False
                t = dict(t, prompt="⟲ Context limit reached; the conversation was compacted and Claude carried on from a summary (automatic message).")
            body = render_events(t["events"])
            if m.get("omit_response"):
                body = f'<div class="omitted">[Response omitted from this release: {html.escape(m["omit_response"])}]</div>'
            ntool = f' <span class="n">· {t["n_tools"]} tool call{"s" * (t["n_tools"] != 1)}</span>' if t["n_tools"] else ""
            rows.append(
                f'<div class="turn{" minor" * minor}" id="t-{sid}-{i}"><div class="row"><span class="ts">{fmt_ts(t["ts"])[5:]}</span>'
                f'<div class="prompt clamp">{html.escape(t["prompt"])}</div></div>{mid}'
                f'<details class="resp"><summary>{html.escape(summ)}{ntool}</summary><div class="body">{body}</div></details></div>')
            if a.dump:
                digest.append({"key": key, "ts": t["ts"], "prompt": t["prompt"][:1500], "recap": t["recap"],
                               "n_tools": t["n_tools"], "chapters": t["chapters"],
                               "reply": "\n---\n".join(e["text"] for e in t["events"] if e["kind"] == "assistant")[-2500:]})
        if hidden:
            rows.append(f'<div class="stub">· {hidden} minor exchange{"s" * (hidden > 1)} hidden ·</div>')
        if sid in CUTOFF:
            rows.append('<div class="omitted">[The session continued after this point with preparing the release: '
                        'setting up the public repository, and reviewing this transcript for material that should not '
                        'be published. Those exchanges are not included.]</div>')
        parts.append("".join(rows))

    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>T CrB sessions</title><style>{CSS}</style><script>{JS}</script></head><body><main>
<h1>The orbit of T CrB as seen by Gaia: the Claude Code sessions</h1>
<div class="meta">{n_all} exchanges ({n_minor} marked minor) · generated {dt.datetime.now().strftime('%Y-%m-%d %H:%M')}</div>
{INTRO}
<nav class="toc">{''.join(toc)}</nav>
<div class="toolbar"><button onclick="setAll(true)">Expand all</button> <button onclick="setAll(false)">Collapse all</button>
<label><input type="checkbox" id="cb-minor" onchange="document.body.classList.toggle('showminor',this.checked)"> show minor exchanges</label>
<label><input type="checkbox" onchange="document.body.classList.toggle('notools',this.checked)"> hide tool calls</label></div>
{''.join(parts)}
</main></body></html>"""
    a.out.write_text(page, encoding="utf-8")
    if a.dump:
        a.dump.write_text(json.dumps(digest, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"{a.out}: {a.out.stat().st_size / 1e6:.1f} MB, {n_all} exchanges, {n_minor} minor; {len(scrub.hits)} redactions")
    for s, kind, ctx in scrub.hits:
        print(f"  [{s[:8]}] {kind}: …{ctx[:120]}…")


if __name__ == "__main__":
    main()
