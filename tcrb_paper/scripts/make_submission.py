"""Build the submission package (arXiv and MNRAS) from the Overleaf source, without touching the source itself.

    python tcrb_paper/scripts/make_submission.py [--overleaf tcrb_paper/overleaf] [--out tcrb_paper/submission]

Writes to --out:
  arxiv/                       the flat source tree that was test-compiled (ms.tex, ms.bbl, mnras.cls, figures/)
  tcrb_dr4_source.tar.gz       that tree, ready to upload to arXiv (and to MNRAS as the LaTeX source)
  tcrb_dr4.pdf                 the PDF compiled from exactly that tree
  arxiv_metadata.txt           title, authors, plain-text abstract, comments, categories, for the arXiv form
  CHECKS.txt                   what was checked, and anything that still needs a human decision

What it does to the source copy:
  * inlines the \\input{tab_*} tables;
  * removes every TeX comment (co-author threads, Claude's replies, reminders): full-line comments are dropped,
    inline comments are cut back to a bare '%' so that line joins are unchanged;
  * keeps only the figures that are actually included;
  * compiles with BibTeX once, keeps the resulting .bbl (arXiv does not run BibTeX), and then re-compiles the
    package on its own in a clean directory to prove it is self-contained.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tarfile
import unicodedata
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
MACROS = {  # for the plain-text arXiv abstract
    r"\porb": r"P_{\rm orb}", r"\Krg": r"K_{\rm RG}", r"\Mrg": r"M_{\rm RG}", r"\Mwd": r"M_{\rm WD}",
    r"\Msun": r"M_\odot", r"\fhot": r"f_{\rm hot}",
}


def strip_comments(tex: str) -> str:
    out = []
    for line in tex.splitlines():
        if line.lstrip().startswith("%"):
            continue
        m = re.search(r"(?<!\\)%", line)
        out.append(line[:m.start() + 1] if m else line)
    text = "\n".join(out) + "\n"
    return re.sub(r"\n{3,}", "\n\n", text)


def inline_inputs(tex: str, src: Path) -> str:
    def rep(m):
        f = src / (m.group(1) if m.group(1).endswith(".tex") else m.group(1) + ".tex")
        return f.read_text()
    return re.sub(r"\\input\{([^}]+)\}", rep, tex)


def run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def pdftext(pdf: Path) -> str:
    return subprocess.run(["pdftotext", str(pdf), "-"], capture_output=True, text=True).stdout


def pixel_compare(a: Path, b: Path, dpi: int = 150) -> tuple[int, int]:
    """Render both PDFs and count pages whose pixels are identical."""
    with tempfile.TemporaryDirectory() as tmp:
        for tag, pdf in (("a", a), ("b", b)):
            subprocess.run(["pdftoppm", "-r", str(dpi), str(pdf), f"{tmp}/{tag}"], check=True)
        pa = sorted(Path(tmp).glob("a-*.ppm"))
        pb = sorted(Path(tmp).glob("b-*.ppm"))
        same = sum(x.read_bytes() == y.read_bytes() for x, y in zip(pa, pb))
        return same, max(len(pa), len(pb))


def latex(d: Path, name: str, bib: bool) -> tuple[Path, str]:
    run(["pdflatex", "-interaction=nonstopmode", name + ".tex"], d)
    if bib:
        run(["bibtex", name], d)
    for _ in range(2):
        run(["pdflatex", "-interaction=nonstopmode", name + ".tex"], d)
    return d / (name + ".pdf"), (d / (name + ".log")).read_text(errors="replace")


def text_abstract(arxiv_abstract: str) -> str:
    """Abstract with no TeX and only common characters, for web forms such as ScholarOne (whose XML parser rejects
    e.g. the mathematical-italic characters that copying from a PDF produces)."""
    a = arxiv_abstract
    for k, v in [(r"P_{\rm orb}", "P_orb"), (r"K_{\rm RG}", "K_RG"), (r"M_{\rm RG}", "M_RG"), (r"M_{\rm WD}", "M_WD"),
                 (r"M_\odot", "M_sun"), (r"\simeq", "~"), (r"\pm", "±"), (r"^\circ", "°"), (r"\alpha", "alpha"),
                 (r"\varpi", "parallax"), (r"\sigma", " sigma"), ("–", "-"), ("Å", "A")]:
        a = a.replace(k, v)
    a = a.replace("$", "")
    a = a.replace("parallax parallax", "parallax")
    a = re.sub(r"\s+", " ", a).strip()
    bad = sorted({c for c in a if ord(c) > 0xFF or c in "<>&\\{}^_" and c != "_"})
    assert not bad, f"unsafe characters left in the plain abstract: {bad}"
    return a


def plain_abstract(tex: str) -> str:
    a = tex.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0].strip()
    for k, v in MACROS.items():
        a = a.replace(k, v)
    a = re.sub(r"~?\\kms", " km/s", a)
    a = a.replace(r"\ebv", "E(B-V)").replace(r"\Gaia\ ", "Gaia ").replace(r"\Gaia", "Gaia")
    a = a.replace(r"\AA\ ", "Å ").replace(r"\AA", "Å")
    a = re.sub(r"\\(?:textit|emph|textbf)\{([^}]*)\}", r"\1", a)
    a = re.sub(r"\$([^$]*)\$", lambda m: "$" + m.group(1).strip() + "$", a)
    a = a.replace("~", " ").replace("--", "–")
    return re.sub(r"\s+", " ", a).strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--overleaf", type=Path, default=HERE / "overleaf")
    ap.add_argument("--out", type=Path, default=HERE / "submission")
    a = ap.parse_args()
    src, out = a.overleaf, a.out
    if out.exists():
        shutil.rmtree(out)
    pkg = out / "arxiv"
    (pkg / "figures").mkdir(parents=True)

    tex = strip_comments(inline_inputs((src / "main.tex").read_text(), src))
    checks = []
    for pat, what in [(r"\\todo\{", "\\todo"), (r"TODO|FIXME|XXX(?!\. Received)", "TODO/FIXME"),
                      (r"\\textcolor\{red\}", "red text")]:
        body = tex.split(r"\begin{document}")[1]
        n = len(re.findall(pat, body))
        checks.append(f"{'OK ' if n == 0 else 'CHECK'} {what} in the body: {n}")
    (pkg / "ms.tex").write_text(tex)
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
    for f in figs:
        shutil.copy2(src / f, pkg / f)
    shutil.copy2(src / "mnras.cls", pkg / "mnras.cls")

    # 1. compile with BibTeX in a scratch copy to produce the .bbl
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        shutil.copytree(pkg, t, dirs_exist_ok=True)
        shutil.copy2(src / "refs.bib", t / "refs.bib")
        shutil.copy2(src / "mnras.bst", t / "mnras.bst")
        _, log = latex(t, "ms", bib=True)
        shutil.copy2(t / "ms.bbl", pkg / "ms.bbl")
    # 2. compile the package alone, exactly as arXiv will
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        shutil.copytree(pkg, t, dirs_exist_ok=True)
        pdf, log = latex(t, "ms", bib=False)
        shutil.copy2(pdf, out / "_before_textlayer.pdf")
    # 3. text layer: the maths fonts label their glyphs with Mathematical Alphanumeric Symbols (U+1D400-1D7FF), which
    #    some submission systems (ScholarOne) cannot parse. Map just those glyphs to their plain equivalents (NFKC: 𝑃 -> P,
    #    𝛼 -> α). This changes only what the PDF copies as, not how it looks; the pages are compared pixel by pixel below.
    astral = sorted({c for c in pdftext(out / "_before_textlayer.pdf") if ord(c) > 0xFFFF})
    if astral:
        lines = ["% copy-and-paste text for maths letters (pdfTeX ToUnicode; no visual change)"]
        for c in astral:
            plain = unicodedata.normalize("NFKC", c)
            if plain != c and all(ord(p) <= 0xFFFF for p in plain):
                lines.append(f"\\pdfglyphtounicode{{u{ord(c):04X}}}{{{' '.join(f'{ord(p):04X}' for p in plain)}}}")
        tex2 = (pkg / "ms.tex").read_text()
        anchor = "\\begin{document}"
        tex2 = tex2.replace(anchor, "\n".join(lines) + "\n" + anchor, 1)
        (pkg / "ms.tex").write_text(tex2)
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        shutil.copytree(pkg, t, dirs_exist_ok=True)
        pdf, log = latex(t, "ms", bib=False)
        shutil.copy2(pdf, out / "tcrb_dr4.pdf")
    left = sorted({c for c in pdftext(out / "tcrb_dr4.pdf") if ord(c) > 0xFFFF})
    same, n_pages = pixel_compare(out / "_before_textlayer.pdf", out / "tcrb_dr4.pdf")
    (out / "_before_textlayer.pdf").unlink()
    checks += [f"{'OK ' if not left else 'FAIL'} text layer: {len(astral)} maths-alphabet characters mapped to plain ones; "
               f"{len(left)} left {''.join(left)}",
               f"{'OK ' if same == n_pages else 'FAIL'} pages pixel-identical before/after the text-layer mapping "
               f"(150 dpi): {same}/{n_pages}"]
    errors = [l for l in log.splitlines() if l.startswith("!")]
    undef = len(re.findall(r"undefined", log))
    over = re.findall(r"Overfull \\hbox \((\d+\.\d+)pt", log)
    big = [x for x in over if float(x) > 5]
    pages = re.search(r"Output written on .*?\((\d+) pages", log)
    checks += [f"{'OK ' if not errors else 'FAIL'} LaTeX errors: {len(errors)} {errors[:3]}",
               f"{'OK ' if undef == 0 else 'FAIL'} undefined references/citations: {undef}",
               f"{'OK ' if not big else 'CHECK'} overfull boxes > 5pt: {len(big)} {big[:5]}",
               f"INFO pages: {pages.group(1) if pages else '?'}; figures: {len(figs)}"]
    ref_pdf = src / "main.pdf"
    if ref_pdf.exists():
        n_ref = re.search(r"Pages:\s+(\d+)", run(["pdfinfo", str(ref_pdf)], src).stdout)
        checks.append(f"INFO Overleaf build has {n_ref.group(1) if n_ref else '?'} pages")

    with tarfile.open(out / "tcrb_dr4_source.tar.gz", "w:gz") as tf:
        for p in sorted(pkg.rglob("*")):
            if p.is_file():
                tf.add(p, arcname=str(p.relative_to(pkg)))
    size = (out / "tcrb_dr4_source.tar.gz").stat().st_size / 1e6
    checks.append(f"{'OK ' if size < 50 else 'FAIL'} tarball size {size:.1f} MB (arXiv limit 50 MB)")

    # arXiv metadata
    title = re.search(r"\\title(?:\[[^\]]*\])?\{(.*)\}\s*$", tex, re.M).group(1)
    title = re.sub(r"\\(?:textit|emph)\{([^}]*)\}", r"\1", title)
    auth_block = re.search(r"\\author(?:\[[^\]]*\])?\{(.*?)\\\\", tex, re.S).group(1)
    auth_block = re.sub(r"\\thanks\{[^}]*\}|\$\^\{[\d,]+\}\$", "", auth_block)
    names = [n.strip(" ,\n") for n in re.split(r",|\band\b", auth_block)]
    names = [n for n in names if re.fullmatch(r"[A-Z][\w.-]*(?: [A-Z][\w.-]*)+", n)]
    abstract = plain_abstract(tex)
    text_abs = text_abstract(abstract)
    meta = f"""TITLE
{title}

AUTHORS (arXiv format)
{", ".join(names)}

ABSTRACT ({len(abstract)} characters; arXiv limit 1920)
{abstract}

COMMENTS
{pages.group(1) if pages else '?'} pages, {len(figs)} figures. Submitted to MNRAS. The analysis and first draft were produced with Claude (Anthropic), directed and checked by the human authors; code, data and the full session transcript are at https://github.com/lazygun37/tcrb-gaia-dr4

ABSTRACT, PLAIN TEXT (for MNRAS / ScholarOne and other web forms: no TeX, Latin-1 characters only)
{text_abs}

CATEGORIES (suggested)
primary: astro-ph.SR    cross-list: astro-ph.HE

JOURNAL-REF / DOI / REPORT-NO
(leave empty until published)
"""
    (out / "arxiv_metadata.txt").write_text(meta)
    checks.append(f"{'OK ' if len(abstract) <= 1920 else 'FAIL'} arXiv abstract length {len(abstract)} (limit 1920)")
    (out / "CHECKS.txt").write_text("\n".join(checks) + "\n")
    print("\n".join(checks))
    print(f"\nwrote {out}/: tcrb_dr4_source.tar.gz, tcrb_dr4.pdf, arxiv_metadata.txt, CHECKS.txt")


if __name__ == "__main__":
    main()
