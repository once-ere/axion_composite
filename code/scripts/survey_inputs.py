#!/usr/bin/env python3
"""survey_inputs.py -- Stage 1 of PROJECT axion_composite: the symbol survey behind the MASTER provenance.

For every input file in the project folder (papers, notebooks, e-mails saved as PDF, the context and prompt files)
it records: SHA-256, size, kind, number of pages (PDF), and the number of occurrences of each candidate glyph
(Greek letters and the other symbols the project uses).  It writes ONLY these counts (data/survey/glyph_counts.csv
and data/survey/inputs.csv); no text of any input is written, because the inputs are copyrighted or private.

Text is extracted with pdftotext (PDF), read directly (.md, .txt) or from the Wolfram notebook source (.nb), where
Greek letters appear as named characters \\[Alpha] etc.; both spellings are counted.
Run: python3 code/scripts/survey_inputs.py    (standard library + the pdftotext program)
"""
import hashlib, os, subprocess, csv, re

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUTPUTS = {'README.md', 'README.pdf', 'README.tex', 'NEW HARD RULES.md', 'NEW HARD RULES.pdf', 'NEW HARD RULES.tex', 'LICENSE', '.gitignore'}
GREEK = ['Alpha', 'Beta', 'Gamma', 'Delta', 'Epsilon', 'Zeta', 'Eta', 'Theta', 'Iota', 'Kappa', 'Lambda', 'Mu', 'Nu', 'Xi',
         'Omicron', 'Pi', 'Rho', 'Sigma', 'Tau', 'Upsilon', 'Phi', 'Chi', 'Psi', 'Omega']
UPPER = 'ΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣΤΥΦΧΨΩ'
LOWER = 'αβγδεζηθικλμνξοπρστυφχψω'
EXTRA = {'varkappa': 'ϰ', 'vartheta': 'ϑ', 'varphi': 'ϕ', 'varrho': 'ϱ', 'varsigma': 'ς', 'varepsilon': 'ϵ',
         'Qoppa': 'Ϙ', 'Sampi': 'Ϡ', 'Digamma': 'Ϝ', 'Stigma': 'Ϛ', 'mho': '℧', 'daleth': 'ℸ', 'beth': 'ℶ', 'gimel': 'ℷ',
         'aleph': 'ℵ', 'Upsilonhook': 'ϒ'}
NB = {'varkappa': 'CurlyKappa', 'vartheta': 'CurlyTheta', 'varphi': 'CurlyPhi', 'varrho': 'CurlyRho',
      'varsigma': 'FinalSigma', 'varepsilon': 'CurlyEpsilon', 'Qoppa': 'Koppa', 'Sampi': 'Sampi', 'Digamma': 'Digamma',
      'Stigma': 'Stigma', 'mho': 'Mho', 'daleth': 'Daleth', 'beth': 'Beth', 'gimel': 'Gimel', 'aleph': 'Aleph',
      'Upsilonhook': 'CurlyCapitalUpsilon'}


def tex(t, name):
    """Number of LaTeX spellings \\name of a glyph: the macro followed by any character that is not a letter
    (so that \\eta is not counted inside \\beta or \\zeta, and \\kappa is not counted inside \\varkappa)."""
    return len(re.findall(r'(?<![A-Za-z])\\' + name + r'(?![A-Za-z])', t))


def kind(fn):
    if fn.endswith('.pdf'):
        return 'pdf'
    if fn.endswith('.nb'):
        return 'notebook'
    if fn.endswith(('.md', '.txt')):
        return 'text'
    return 'other'


def text_of(path, k):
    if k == 'pdf':
        r = subprocess.run(['pdftotext', '-q', '-enc', 'UTF-8', path, '-'], capture_output=True)
        return r.stdout.decode('utf-8', 'replace')
    with open(path, 'rb') as fh:
        return fh.read().decode('utf-8', 'replace')


def pages(path):
    r = subprocess.run(['pdfinfo', path], capture_output=True)
    m = re.search(rb'Pages:\s+(\d+)', r.stdout)
    return int(m.group(1)) if m else -1


def main():
    files = sorted(f for f in os.listdir(ROOT) if os.path.isfile(os.path.join(ROOT, f)) and f not in OUTPUTS
                   and not f.startswith('.') and kind(f) != 'other' and not f.endswith(('.aux', '.log', '.out', '.toc')))
    names = [f'{n}(upper)' for n in GREEK] + [f'{n.lower()}(lower)' for n in GREEK] + list(EXTRA)
    rows, info = [], []
    for f in files:
        p = os.path.join(ROOT, f)
        k = kind(f)
        h = hashlib.sha256(open(p, 'rb').read()).hexdigest()
        t = text_of(p, k)
        cnt = {}
        for i, n in enumerate(GREEK):
            cnt[f'{n}(upper)'] = t.count(UPPER[i]) + (t.count('\\[Capital' + n + ']') if k == 'notebook' else 0) + tex(t, n)
            cnt[f'{n.lower()}(lower)'] = t.count(LOWER[i]) + (t.count('\\[' + n + ']') if k == 'notebook' else 0) + tex(t, n.lower())
        for n, ch in EXTRA.items():
            cnt[n] = t.count(ch) + (t.count('\\[' + NB[n] + ']') if k == 'notebook' else 0) + tex(t, n)
        rows.append([f] + [cnt[n] for n in names])
        info.append([f, k, os.path.getsize(p), pages(p) if k == 'pdf' else '', h, len(t)])
        print(f'{k:8s} {os.path.getsize(p):>10d}  {f}')
    os.makedirs(os.path.join(ROOT, 'data', 'survey'), exist_ok=True)
    with open(os.path.join(ROOT, 'data', 'survey', 'glyph_counts.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['file'] + names)
        w.writerows(rows)
    with open(os.path.join(ROOT, 'data', 'survey', 'inputs.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['file', 'kind', 'bytes', 'pdf_pages', 'sha256', 'extracted_characters'])
        w.writerows(info)


if __name__ == '__main__':
    main()
