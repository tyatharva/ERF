"""quotes.py <text file> <quote>...: is each quote really in the paper?  Ignores line breaks, hyphenation, ligatures and quote marks."""
import sys,re,unicodedata
def n(s): s=unicodedata.normalize('NFKD',s); s=re.sub(r'[-\u2010-\u2015\u00ad]\s*\n\s*','',s); return re.sub(r'[^a-z0-9]','',s.lower())
t=n(open(sys.argv[1],errors='replace').read())
for q in sys.argv[2:]: print('found  ' if all(n(p) in t for p in q.split('...') if n(p)) else 'MISSING',q[:110])
