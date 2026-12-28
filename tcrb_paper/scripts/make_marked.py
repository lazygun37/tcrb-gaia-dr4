"""Build the 'changes highlighted' version of the paper that MNRAS asks for with a revision.

    python tcrb_paper/scripts/make_marked.py [--old fc808c0] [--out tcrb_paper/revision/marked]

Compares the current overleaf/main.tex with the version submitted to MNRAS (Overleaf commit fc808c0, 10 Dec 2026)
sentence by sentence and prints every new or altered sentence in blue. Tables and figures whose source or caption
changed are blue as a whole. Deleted text is not shown (the response letter describes it). Neither the Overleaf source
nor the submission package is touched.

latexdiff is not installed here; working at the level of sentences also reads better for a revision of this size.
"""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from make_submission import strip_comments  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
OV = HERE / "overleaf"
ENV = re.compile(r"\\begin\{(figure\*?|table\*?|equation|split|enumerate|keywords)\}.*?\\end\{\1\}", re.S)
norm = lambda t: re.sub(r"\s+", " ", re.sub(r"(?m)%$", "", t)).strip()  # noqa: E731


def balanced(t):
    """True if braces and dollar signs are balanced, so that t can be wrapped in a colour group."""
    u = re.sub(r"\\[{}$]", "", t)
    return u.count("{") == u.count("}") and u.count("$") % 2 == 0 and u.count(r"\begin") == u.count(r"\end")


def sentences(par):
    """Split a paragraph into balanced sentences (concatenation gives back the paragraph)."""
    out, cur = [], ""
    for p in re.split(r"(?<=[.?!)])(?=\s+(?:[A-Z$\\`]|\n))", par):
        cur += p
        if balanced(cur):
            out.append(cur)
            cur = ""
    return out + ([cur] if cur else [])


def inline(tex, read):
    """Replace \\input{tab_*} by the table source returned by read(name)."""
    return re.sub(r"\\input\{(tab_\w+)\}", lambda m: read(m.group(1) + ".tex"), tex)


def blue(t):
    """Colour t, keeping leading white space, section commands and list items outside the group."""
    lead = re.match(r"(?:\s|\\item\b|\\(?:sub)*section\*?\{[^{}]*\}|\\label\{[^}]*\}|\\appendix\b|\\noindent\b|\\medskip\b)*", t).group(0)
    rest = t[len(lead):]
    return lead + (r"{\color{blue}" + rest + "}" if rest.strip() else "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default="fc808c0")
    ap.add_argument("--out", default=str(HERE / "revision/marked"))
    a = ap.parse_args()
    show = lambda f: subprocess.run(["git", "-C", str(OV), "show", f"{a.old}:{f}"], capture_output=True, text=True, check=True).stdout  # noqa: E731
    old = strip_comments(inline(show("main.tex"), show))
    new = strip_comments(inline((OV / "main.tex").read_text(), lambda f: (OV / f).read_text()))
    head, body = new.split(r"\maketitle", 1)
    body, tail = body.split(r"\bsp", 1)

    old_env = {norm(m.group(0)) for m in ENV.finditer(old)}
    old_sent = set()
    for par in re.split(r"\n\s*\n", ENV.sub("\n\n", old)):
        old_sent |= {norm(blue(s)) for s in sentences(par)}
    # also compare list items of the summary
    for m in re.finditer(r"\\begin\{enumerate\}(.*?)\\end\{enumerate\}", old, re.S):
        for it in re.split(r"(?=\\item\b)", m.group(1)):
            old_sent |= {norm(blue(s)) for s in sentences(it)}

    def text(t):
        """Colour the sentences of running text that the old version does not contain."""
        return "".join(par if re.fullmatch(r"\s*", par) else
                       "".join(s if norm(blue(s)) in old_sent else blue(s) for s in sentences(par))
                       for par in re.split(r"(\n\s*\n)", t))

    out, pos, n_env = [], 0, 0
    for m in ENV.finditer(body):
        out.append(text(body[pos:m.start()]))
        e, kind = m.group(0), m.group(1)
        if kind == "enumerate":
            b, inner, z = re.match(r"(\\begin\{enumerate\})(.*)(\\end\{enumerate\})", e, re.S).groups()
            e = b + "".join(text(it) for it in re.split(r"(?=\\item\b)", inner)) + z
        elif norm(e) not in old_env and kind != "keywords":
            n_env += 1
            if kind.startswith(("figure", "table")):
                e = e.replace(m.group(0)[:m.group(0).index("}") + 1], m.group(0)[:m.group(0).index("}") + 1] + r"\color{blue}", 1)
            else:
                e = r"{\color{blue}" + e + "}"
        out.append(e)
        pos = m.end()
    out.append(text(body[pos:]))
    # the abstract environment sets its own colour, so the group must go inside it (the whole abstract was rewritten)
    out = ["".join(out).replace(r"{\color{blue}\begin{abstract}", r"\begin{abstract}\color{blue}", 1)
           .replace(r"\end{abstract}}", r"\end{abstract}", 1)]
    marked = head.replace(r"\begin{document}", r"\begin{document}") + r"\maketitle" + "".join(out) + r"\bsp" + tail

    dst = Path(a.out)
    shutil.rmtree(dst, ignore_errors=True)
    dst.mkdir(parents=True)
    shutil.copytree(OV / "figures", dst / "figures")
    for f in ("mnras.cls", "mnras.bst", "refs.bib"):
        shutil.copy(OV / f, dst / f)
    (dst / "marked.tex").write_text(marked)
    run = lambda c: subprocess.run(c, cwd=dst, capture_output=True, text=True, errors="replace")  # noqa: E731
    run(["pdflatex", "-interaction=nonstopmode", "marked.tex"])
    run(["bibtex", "marked"])
    for _ in range(3):
        r = run(["pdflatex", "-interaction=nonstopmode", "marked.tex"])
    err = [ln for ln in r.stdout.splitlines() if ln.startswith("!")]
    print(f"coloured sentences: {marked.count('{' + chr(92) + 'color{blue}')}, changed floats/equations: {n_env}; LaTeX errors: {err[:5]}")
    print("wrote", dst / "marked.pdf")


if __name__ == "__main__":
    main()
