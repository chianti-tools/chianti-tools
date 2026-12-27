#!/usr/bin/env python3
"""Rebuild the print-oriented user guide from the canonical Sphinx Markdown."""
from pathlib import Path
import re, subprocess
DOCS=Path(__file__).resolve().parent
LATEX=DOCS/'latex'
text=(DOCS/'user_guide.md').read_text()
ticks=chr(96)*3
# MyST literalinclude contains generated text, never re-run science examples.
def include(m):
    path=(DOCS/'sphinx'/m[1]).resolve()
    return '\n\\lstinputlisting[style=ctterminal]{../generated/'+path.name+'}\n'
text=re.sub(r'^'+ticks+r'\{literalinclude\} ([^\n]+)\n.*?^'+ticks+r'\s*$',include,text,flags=re.M|re.S)
def figure(m):
    path=m[1]
    # Sphinx uses PNG; the print guide must use a supplied EPS counterpart.
    source=(DOCS/'sphinx'/path).resolve()
    if source.suffix.lower() != '.eps':
        eps=source.with_suffix('.eps')
        if not eps.is_file():
            raise FileNotFoundError(f'Missing EPS counterpart for {path}: {eps}')
        path=str(Path(path).with_suffix('.eps'))
    elif not source.is_file():
        raise FileNotFoundError(f'Missing EPS figure: {source}')
    content=m[2];caption=' '.join(l.strip() for l in content.splitlines() if l.strip() and not l.startswith(':'))
    width=re.search(r':width:\s*(\d+)%',content)
    return '!['+caption+']('+path+'){width='+str(width[1] if width else 80)+'%}\n'
text=re.sub(r'^'+ticks+r'\{figure\} ([^\n]+)\n(.*?)^'+ticks+r'\s*$',figure,text,flags=re.M|re.S)
text=re.sub(r'^# [^\n]+\n','',text,count=1,flags=re.M)
text=re.sub(r'^(#{2,3}) (?:\d+\.)+\d*\.?\s+',r'\1 ',text,flags=re.M)
text=text.replace('## Appendix A.','\\appendix\n\n##').replace('## Appendix B.','##')
# Pandoc automatically enumerates headings through LaTeX counters.
body=subprocess.run(['pandoc','-f','markdown+raw_tex+tex_math_dollars','-t','latex','--listings','--shift-heading-level-by=-1'],input=text,text=True,capture_output=True,check=True).stdout
# Preserve the tagged examples and live output references.
for m in reversed(list(re.finditer(r'\\lstinputlisting\[style=ctterminal\]\{../generated/([^}]+)\}',body))):
    start=body.rfind('\\begin{lstlisting}',0,m.start())
    if start<0 or not body[start:].startswith('\\begin{lstlisting}[language=Python]'):
        raise ValueError('No preceding Python listing for '+m[1])
    body=body[:start]+'% chianti-tools-doc-output: '+m[1]+'\n'+body[start:]
body=body.replace('\\appendix','\\input{m12_11_7-supplement.tex}\n\\appendix',1)
# Preserve the established project template (including listings and EPS logo).
template=(LATEX/'user_guide_template.tex').read_text()
(LATEX/'user_guide.tex').write_text(template+body+'\n\\end{document}\n')
