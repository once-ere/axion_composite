#!/usr/bin/env python3
"""md2tex.py -- convert a Markdown document of PROJECT axion_composite into LaTeX.

WHY THIS PROGRAM EXISTS
    The author's rule C4 requires every Markdown document to exist also as a LaTeX
    (.tex) file compiled to PDF.  The computer of the project has no pandoc, so this
    small converter, written with the Python standard library only, translates the
    subset of Markdown that the documents of the project use.

THE SUBSET OF MARKDOWN THAT IS UNDERSTOOD
    * a front matter between two lines '---' at the top, with the keys
      title, subtitle, date (each 'key: "value"');
    * headings '#', '##', '###', '####'  -> \\section, \\subsection, \\subsubsection,
      \\paragraph (a leading number such as "3.2" in the Markdown heading is dropped,
      because LaTeX numbers the sections itself); a top-level heading 'Appendix X. Title'
      switches LaTeX to appendix numbering (\\appendix) and becomes \\section{Title}, lettered X;
    * paragraphs (consecutive non-empty lines);
    * emphasis *x* -> \\emph{x}, strong **x** -> \\textbf{x}, inline code `x` -> \\texttt{x};
    * inline mathematics $...$ and display mathematics $$...$$ (passed to LaTeX unchanged;
      a display may span several lines);
    * bullet lists ('* ' or '- ') and numbered lists ('1. '), with nesting by indentation;
    * pipe tables (a header line, a line of dashes, body lines);
    * fenced code blocks between lines '```' (printed verbatim);
    * images '![caption](path)' alone on a line -> a figure;
    * block quotes '> ' -> a quote environment;
    * links [text](url) -> \\href{url}{text}.

USAGE
    python3 code/scripts/md2tex.py INPUT.md OUTPUT.tex

    The output is a complete LaTeX document for XeLaTeX (fonts DejaVu Serif, DejaVu Sans
    Mono and Latin Modern Math, all part of TeX Live).
"""
import re
import sys

# ----------------------------------------------------------------------------------
# Escaping of ordinary text.  Mathematics and code are NOT escaped.
# ----------------------------------------------------------------------------------
_ESC = {
    "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_",
    "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
}


def esc(text: str) -> str:
    """Escape the characters that have a special meaning in LaTeX text."""
    return "".join(_ESC.get(ch, ch) for ch in text)


def esc_code(text: str) -> str:
    """Escape text that is printed in the typewriter font (\\texttt)."""
    # a dollar sign in code is printed as it stands (it must not open mathematics)
    t = esc(text).replace("$", "\\$")
    # allow a line break after '/', '_', '.' and '-' so that long paths do not stick out of the margin
    t = t.replace("-", "-{}\\allowbreak{}").replace("/", "/\\allowbreak{}")
    return t.replace("\\_", "\\_\\allowbreak{}").replace(".", ".\\allowbreak{}")


def inline(text: str) -> str:
    """Translate one line (or paragraph) of Markdown text with inline markup.

    The text is cut into pieces: inline mathematics $...$ (kept as is), inline code
    `...` (escaped, typewriter), and ordinary text (escaped, then emphasis, strong
    emphasis and links are translated).  Each piece of mathematics or code is first replaced
    by a placeholder, so that strong emphasis or emphasis around it (a bold heading that
    begins with a symbol, for instance) is still recognized; the pieces are put back at the end."""
    kept = []
    pattern = re.compile(r"(\$\$.+?\$\$|(?<!\\)\$(?:\\\$|[^$])+?\$|`[^`]+`)")

    def keep(m):
        tok = m.group(0)
        if tok.startswith("`"):
            kept.append(r"\texttt{" + esc_code(tok[1:-1]) + "}")
        elif tok.startswith("$$"):
            kept.append(r"\[" + tok[2:-2] + r"\]")
        else:
            kept.append(tok)
        return f"\x01{len(kept)-1}\x01"

    t = _text(pattern.sub(keep, text))
    return re.sub("\x01(\\d+)\x01", lambda m: kept[int(m.group(1))], t)


def _text(t: str) -> str:
    """Ordinary text: links, strong emphasis, emphasis; everything else escaped."""
    if not t:
        return ""
    links = []

    def keep_link(m):
        links.append((m.group(1), m.group(2)))
        return f"\x00L{len(links)-1}\x00"

    t = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", keep_link, t)
    t = esc(t)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"\\emph{\1}", t)
    t = re.sub(r'"([^"]*)"', r"``\1''", t)

    def put_link(m):
        txt, url = links[int(m.group(1))]
        return r"\href{" + url.replace("%", r"\%").replace("#", r"\#") + "}{" + esc(txt) + "}"

    t = re.sub("\x00L(\\d+)\x00", put_link, t)
    return t


# ----------------------------------------------------------------------------------
# Block structure
# ----------------------------------------------------------------------------------
HEAD = {1: "section", 2: "subsection", 3: "subsubsection", 4: "paragraph"}


def table(lines):
    """Translate a pipe table (list of lines) into a longtable with paragraph columns."""
    rows = [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in lines]
    header, body = rows[0], rows[2:]
    ncol = len(header)
    lens = [max(len(r[i]) if i < len(r) else 0 for r in [header] + body) for i in range(ncol)]
    total = sum(max(l, 3) for l in lens)
    widths = [max(0.07, 0.96 * max(l, 3) / total) for l in lens]
    # a column is never narrower than its longest single word (about 0.0115 of the line per character)
    def longest_word(i):
        words = [w for r in [header] + body if i < len(r) for w in re.split(r"\s+", re.sub(r"\$[^$]*\$", "xxxx", r[i]))]
        return max([len(w) for w in words] + [3])
    mins = [min(0.45, 0.0115 * longest_word(i) + 0.03) for i in range(ncol)]
    for _ in range(5):
        fixed = [i for i in range(ncol) if widths[i] < mins[i]]
        for i in fixed:
            widths[i] = mins[i]
        free = [i for i in range(ncol) if i not in fixed]
        excess = sum(widths) - 0.96
        if excess <= 0 or not free:
            break
        tot_free = sum(widths[i] for i in free)
        for i in free:
            widths[i] -= excess * widths[i] / tot_free
    spec = "".join(r">{\raggedright\arraybackslash}p{%.3f\linewidth}" % (w - 0.025) for w in widths)
    out = [r"\begin{small}", r"\begin{longtable}{" + spec + "}", r"\toprule"]
    out.append(" & ".join(r"\textbf{" + inline(c) + "}" for c in header) + r" \\")
    out.append(r"\midrule")
    out.append(r"\endhead")
    for r in body:
        r = r + [""] * (ncol - len(r))
        out.append(" & ".join(inline(c) for c in r[:ncol]) + r" \\")
    out.append(r"\bottomrule")
    out.append(r"\end{longtable}")
    out.append(r"\end{small}")
    return "\n".join(out)


LIST_RE = re.compile(r"^(\s*)([*-]|\d+\.)\s+(.*)$")


def convert(md: str) -> str:
    lines = md.split("\n")
    meta = {}
    i = 0
    if lines and lines[0].strip() == "---":
        i = 1
        while i < len(lines) and lines[i].strip() != "---":
            m = re.match(r'(\w+):\s*"?(.*?)"?\s*$', lines[i])
            if m:
                meta[m.group(1)] = m.group(2)
            i += 1
        i += 1
    body = []
    in_appendix = False   # set once the first '# Appendix X.' heading has been met
    para = []
    stack = []  # open lists: (environment, indentation)

    def flush_para():
        if para:
            body.append(inline(" ".join(para)) + "\n")
            para.clear()

    def close_lists(to_indent=-1):
        while stack and stack[-1][1] > to_indent:
            body.append(r"\end{%s}" % stack.pop()[0])

    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if s.startswith("```"):                                   # code block
            flush_para(); close_lists()
            i += 1
            code = []
            while i < len(lines) and not lines[i].strip().startswith("```"):
                code.append(lines[i])
                i += 1
            # \XeTeXinterchartokenstate=1 switches on, inside this block only, the fallback font for
            # the characters that DejaVu Sans Mono lacks (see \VerbFallbackClass in the preamble).
            body.append(r"\begin{small}\XeTeXinterchartokenstate=1" + "\n" + r"\begin{verbatim}" + "\n"
                        + "\n".join(code) + "\n" + r"\end{verbatim}" + "\n" + r"\end{small}")
            i += 1
            continue
        if s.startswith("$$"):                                    # display mathematics
            flush_para()
            if len(s) > 3 and s.endswith("$$"):
                block = [s[2:-2]]
            else:
                block = [s[2:]]
                i += 1
                while i < len(lines) and not lines[i].strip().endswith("$$"):
                    block.append(lines[i])
                    i += 1
                if i < len(lines):
                    block.append(lines[i].strip()[:-2])
            inner = "\n".join(block).strip()
            if inner.startswith(r"\begin{"):
                body.append(r"\[" + "\n" + inner + "\n" + r"\]")
            else:
                body.append(r"\begin{equation*}" + "\n" + inner + "\n" + r"\end{equation*}")
            i += 1
            continue
        if not s:                                                 # blank line
            flush_para()
            i += 1
            continue
        m = re.match(r"^(#{1,4})\s+(.*)$", s)                     # heading
        if m:
            flush_para(); close_lists()
            lev = len(m.group(1))
            title = re.sub(r"^[A-Z]?\d+(\.\d+)*\.?\s+", "", m.group(2))
            # "# Appendix A. Title": switch LaTeX to appendix numbering once (A, B, ...) and drop the
            # word and the letter from the title, which LaTeX then prints as "A Title"
            ma = re.match(r"^Appendix\s+[A-Z]\.?\s+(.*)$", title) if lev == 1 else None
            if ma:
                if not in_appendix:
                    body.append("\\appendix")
                    in_appendix = True
                title = ma.group(1)
            tex_title = inline(title)
            # mathematics in a heading goes also into the PDF bookmarks, which accept plain text only:
            # wrap each $...$ in \texorpdfstring{$...$}{text}, the text being the formula without backslash commands
            def _pdf_safe(mm):
                plain = re.sub(r"\\[A-Za-z]+", " ", mm.group(1))
                plain = re.sub(r"\s+", " ", re.sub(r"[{}^_$\\]", "", plain)).strip() or "formula"
                return "\\texorpdfstring{$" + mm.group(1) + "$}{" + plain + "}"
            tex_title = re.sub(r"\$([^$]+)\$", _pdf_safe, tex_title)
            body.append("\\%s{%s}" % (HEAD[lev], tex_title))
            i += 1
            continue
        if re.match(r"^(-{3,}|\*{3,})$", s):                      # horizontal rule
            flush_para(); close_lists()
            body.append(r"\par\noindent\rule{\linewidth}{0.4pt}\par")
            i += 1
            continue
        if s.startswith("|") and i + 1 < len(lines) and re.match(r"^\|?\s*:?-{2,}", lines[i + 1].strip()):
            flush_para(); close_lists()                           # table
            tl = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tl.append(lines[i])
                i += 1
            body.append(table(tl))
            continue
        m = re.match(r"^!\[(.*)\]\((\S+)\)$", s)                  # image
        if m:
            flush_para(); close_lists()
            body.append(r"\begin{figure}[htbp]\centering" + "\n" +
                        r"\includegraphics[width=0.92\linewidth]{" + m.group(2) + "}\n" +
                        r"\caption{" + inline(m.group(1)) + "}\n" + r"\end{figure}")
            i += 1
            continue
        if s.startswith(">"):                                     # block quote
            flush_para(); close_lists()
            q = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                q.append(lines[i].strip()[1:].strip())
                i += 1
            body.append(r"\begin{quote}" + inline(" ".join(q)) + r"\end{quote}")
            continue
        m = LIST_RE.match(ln)                                     # list item
        if m:
            flush_para()
            indent = len(m.group(1))
            env = "itemize" if m.group(2) in ("*", "-") else "enumerate"
            close_lists(indent)
            if stack and stack[-1][1] == indent and stack[-1][0] != env:
                body.append(r"\end{%s}" % stack.pop()[0])
            if not stack or stack[-1][1] < indent:
                body.append(r"\begin{%s}" % env)
                stack.append((env, indent))
            item = [m.group(3)]
            i += 1
            while (i < len(lines) and lines[i].strip() and not LIST_RE.match(lines[i])
                   and lines[i].startswith(" ") and not lines[i].strip().startswith("$$")):
                item.append(lines[i].strip())
                i += 1
            body.append(r"\item " + inline(" ".join(item)))
            continue
        if stack and not ln.startswith(" "):
            close_lists()
        para.append(s)
        i += 1
    flush_para(); close_lists()

    pre = (PREAMBLE.replace("@TITLE@", inline(meta.get("title", "")))
           .replace("@SUBTITLE@", inline(meta.get("subtitle", "")))
           .replace("@DATE@", inline(meta.get("date", ""))))
    return pre + "\n".join(body) + "\n\\end{document}\n"


PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
% Generated by code/scripts/md2tex.py from the Markdown source of the same name.
% Do not edit this file by hand: edit the .md file and run code/scripts/build_docs.sh.
\usepackage{amsmath,amssymb}
\usepackage{fontspec}
\usepackage{unicode-math}
\setmainfont{DejaVuSerif.ttf}[Scale=0.90,BoldFont=DejaVuSerif-Bold.ttf,ItalicFont=DejaVuSerif-Italic.ttf,BoldItalicFont=DejaVuSerif-BoldItalic.ttf]
\setmonofont{DejaVuSansMono.ttf}[Scale=0.78,BoldFont=DejaVuSansMono-Bold.ttf]
\setmathfont{latinmodern-math.otf}
% Verbatim blocks (reports quoted word for word) may contain characters that the monospaced font
% DejaVu Sans Mono lacks: the mho sign, the semidirect-product signs and the mathematical
% alphanumeric letters such as the script Z.  Inside a verbatim block (where md2tex.py sets
% \XeTeXinterchartokenstate=1) each such character is printed in Latin Modern Math instead of being
% dropped.  Outside verbatim blocks the mechanism is off.
\newfontfamily\VerbFallback{latinmodern-math.otf}[Scale=0.80]
\newXeTeXintercharclass\VerbFallbackClass
\XeTeXcharclass"2127=\VerbFallbackClass
\XeTeXcharclass"22C9=\VerbFallbackClass
\XeTeXcharclass"22CA=\VerbFallbackClass
\newcount\VerbFallbackCount
\VerbFallbackCount="1D400
\loop\XeTeXcharclass\VerbFallbackCount=\VerbFallbackClass
  \advance\VerbFallbackCount by 1
  \ifnum\VerbFallbackCount<"1D800 \repeat
% (A combining mark after such a character stays in the monospaced font, which prints it in the
% next cell, as that font does for every combining mark it cannot attach.)
\XeTeXinterchartoks 0 \VerbFallbackClass = {\begingroup\VerbFallback}
\XeTeXinterchartoks 4095 \VerbFallbackClass = {\begingroup\VerbFallback}
\XeTeXinterchartoks \VerbFallbackClass 0 = {\endgroup}
\XeTeXinterchartoks \VerbFallbackClass 4095 = {\endgroup}
\usepackage[margin=2.2cm]{geometry}
\usepackage{longtable,booktabs,array}
\usepackage{graphicx}
\usepackage[hidelinks]{hyperref}
\usepackage{xcolor}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.55em}
\emergencystretch=3em
\sloppy
\title{@TITLE@\\[0.4em]\large @SUBTITLE@}
\author{PROJECT axion\_composite}
\date{@DATE@}
\begin{document}
\maketitle
\tableofcontents
\bigskip
"""

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: md2tex.py INPUT.md OUTPUT.tex")
    with open(sys.argv[1], encoding="utf-8") as f:
        src = f.read()
    with open(sys.argv[2], "w", encoding="utf-8") as f:
        f.write(convert(src))
