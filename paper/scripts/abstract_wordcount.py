"""Abstract word count for MANUSCRIPT.md, reproducible.
Counting rule: take the text from '## Abstract' to the first line that is exactly '---'; split into paragraphs on blank lines;
remove '**'; count whitespace-separated tokens. 'Motivation-Conclusion' excludes the paragraph starting '**Availability'."""
from common import PAPER
t = (PAPER / 'MANUSCRIPT.md').read_text(encoding='utf-8')
a = t.split('## Abstract')[1].split('\n---')[0].strip()
paras = a.split('\n\n')
n = lambda s: len(s.replace('**', '').split())
body = [p for p in paras if not p.startswith('**Availability')]
print('abstract words, Motivation-Conclusion:', sum(n(p) for p in body))
print('abstract words, including Availability:', sum(n(p) for p in paras))
