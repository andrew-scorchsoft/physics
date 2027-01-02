#!/usr/bin/env python3
"""Render a trusted Markdown working manuscript in the repository's house style."""
import argparse
import posixpath
import re
import subprocess
from pathlib import Path

ASSETS = Path(__file__).resolve().parents[1] / "assets"


def plain_tex(value):
    escapes = {"\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "%": r"\%",
               "$": r"\$", "&": r"\&", "#": r"\#", "_": r"\_", "~": r"\textasciitilde{}",
               "^": r"\textasciicircum{}"}
    return "".join(escapes.get(ch, ch) for ch in value)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("markdown", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--id", required=True, help="Existing research or paper identifier, e.g. D440.")
    p.add_argument("--short-title", required=True)
    p.add_argument("--date", required=True)
    p.add_argument("--version", required=True)
    p.add_argument("--author", default="Andrew Lee Ward")
    p.add_argument("--category", default="QUANTUM GRAVITY")
    p.add_argument("--repo-path", help="Repository-relative Markdown path.")
    p.add_argument("--ref", help="Verified immutable commit SHA for portable links.")
    p.add_argument("--preview", action="store_true")
    p.add_argument("--xelatex-format", type=Path, help="Optional existing local XeLaTeX format.")
    args = p.parse_args()
    if bool(args.repo_path) != bool(args.ref):
        p.error("--repo-path and --ref must be supplied together")
    if args.ref and not re.fullmatch(r"[0-9a-f]{40}", args.ref):
        p.error("--ref must be a verified 40-hex commit SHA")
    src = args.markdown.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    first, sep, body = src.read_text(encoding="utf-8").partition("\n")
    if not sep or not first.startswith("# "):
        p.error("source must begin with one plain Markdown title (# ...)")
    title = first[2:].strip()
    # GitHub's fenced math is a display equation, not a code listing in LaTeX.
    # Preserve its contents exactly, and normalize block boundaries on this copy.
    lines = body.splitlines()
    normalized = []
    fence = None
    math_fence = False
    for i, line in enumerate(lines):
        marker = re.match(r"^ {0,3}([`]{3,}|~{3,})(.*)$", line)
        if marker:
            run, info = marker.groups()
            if fence is None:
                fence = run
                math_fence = info.strip() in ("math", "{.math}")
                if normalized and normalized[-1].strip():
                    normalized.append("")
                normalized.append("$$" if math_fence else line)
                continue
            if run[0] == fence[0] and len(run) >= len(fence) and not info.strip():
                normalized.append("$$" if math_fence else line)
                normalized.append("")
                fence = None
                math_fence = False
                continue
        if (fence is None and line.lstrip().startswith("|") and i+1 < len(lines)
                and re.match(r"^\s*\|\s*:?-{3,}", lines[i+1])
                and normalized and normalized[-1].strip()):
            normalized.append("")
        normalized.append(line)
    if fence is not None:
        p.error("unclosed Markdown fence; fix source or use a rendering copy")
    body = "\n".join(normalized) + "\n"
    if args.repo_path:
        def relative(match):
            label, dest = match.groups()
            if (":" in dest or dest.startswith(("#", "/")) or not
                    re.search(r"\.(?:md|py|tex|pdf|toml|ipynb)(?:#.*)?$|^\.\.?/", dest)):
                return match.group()
            path = posixpath.normpath(posixpath.join(posixpath.dirname(args.repo_path), dest))
            return f"[{label}](https://github.com/andrew-scorchsoft/physics/blob/{args.ref}/{path})"
        body = re.sub(r"(?<!!)\[([^\]\n]+)\]\(([^\s()]+)\)", relative, body)
    source_copy = out / (src.stem + ".render.md")
    source_copy.write_text(body, encoding="utf-8")
    values = {"AUTHOR": args.author, "SHORT": args.short_title, "ID": args.id,
              "VERSION": args.version, "DATE": args.date, "CATEGORY": args.category,
              "TITLE": title}
    for name in ("draft-header", "draft-title"):
        data = (ASSETS / (name+".tex")).read_text()
        for k, v in values.items():
            data = data.replace("@@"+k+"@@", plain_tex(v))
        (out/(name+".tex")).write_text(data, encoding="utf-8")
    tex = out/(src.stem+".tex")
    subprocess.run(["pandoc", "-f", "markdown+tex_math_dollars+tex_math_single_backslash",
                    "--to=latex", "--standalone", "--no-highlight", "--shift-heading-level-by=-1",
                    "-V", "papersize=a4", "-V", "fontsize=11pt",
                    "-V", "geometry:margin=22mm,top=21mm,bottom=18mm,headheight=15pt,headsep=8mm",
                    "-V", "colorlinks=true", "-V", "linkcolor=teal", "-V", "urlcolor=teal",
                    "-V", "citecolor=teal", "-V", "title-meta="+title,
                    "-H", str(out/"draft-header.tex"), "-B", str(out/"draft-title.tex"),
                    "--resource-path", str(src.parent), str(source_copy), "-o", str(tex)],
                   check=True)
    t = tex.read_text()
    # On older Pandoc builds an unused highlighting package can be requested;
    # do not remove it from a manuscript which actually uses highlighting.
    t = t.replace(r"\section{Abstract}", r"\subsection*{Abstract}")
    if r"\hl{" not in t:
        t = t.replace("\\ifLuaTeX\n  \\usepackage{luacolor}\n  \\usepackage[soul]{lua-ul}\n\\else\n  \\usepackage{soul}\n\\fi", "")
    tex.write_text(t, encoding="utf-8")
    command = ["xelatex", "-no-shell-escape", "-interaction=nonstopmode", "-halt-on-error"]
    if args.xelatex_format:
        command.append("-fmt="+str(args.xelatex_format.resolve()))
    command.append(tex.name)
    log = out/(src.stem+".compile.log")
    for _ in range(2):
        with log.open("w") as f:
            subprocess.run(command, cwd=out, stdout=f, stderr=subprocess.STDOUT, check=True)
    warnings = [line for line in log.read_text(errors="replace").splitlines()
                if "Missing character:" in line or "Overfull " in line]
    pdf = out/(src.stem+".pdf")
    if args.preview:
        subprocess.run(["pdftoppm", "-r", "100", "-png", str(pdf), str(out/(src.stem+"-preview"))], check=True)
    print(pdf)
    if warnings:
        raise SystemExit("Layout warnings require repair before delivery:\n" + "\n".join(warnings))
    print("Rendered without missing-character or overfull-box warnings. Inspect every page and the science independently.")


if __name__ == "__main__":
    main()
