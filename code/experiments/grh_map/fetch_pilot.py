"""Rebuild the pilot inputs: arXiv metadata for GRH-conditional papers, a seeded sample of 40 math papers,
their full text (pdftotext) and the passages around every GRH / ERH / RH mention.
Outputs (not committed, regenerate locally): txt/, pilot_snippets.json, batch0-3.json."""
import json, os, random, re, subprocess, time, urllib.request, xml.etree.ElementTree as ET
NS = {'a': 'http://www.w3.org/2005/Atom'}
Q = ['abs:%22assuming+GRH%22', 'abs:%22under+GRH%22', 'abs:%22conditional+on+GRH%22', 'abs:%22extended+Riemann+hypothesis%22']


def corpus():
    P = {}
    for q in Q:
        r = ET.fromstring(urllib.request.urlopen(
            f"https://export.arxiv.org/api/query?search_query={q}&max_results=200&sortBy=submittedDate", timeout=60).read())
        for e in r.findall('a:entry', NS):
            i = e.find('a:id', NS).text.split('/abs/')[-1]
            k = i.split('v')[0] if re.match(r'\d{4}\.\d+v\d', i) else i
            P[k] = {'id': i, 'title': ' '.join(e.find('a:title', NS).text.split()),
                    'abstract': ' '.join(e.find('a:summary', NS).text.split()),
                    'published': e.find('a:published', NS).text[:10],
                    'cats': [c.get('term') for c in e.findall('a:category', NS)]}
        time.sleep(3)
    return P


if __name__ == '__main__':
    P = json.load(open('corpus.json')) if os.path.exists('corpus.json') else corpus()
    ids = json.load(open('pilot_ids.json')) if os.path.exists('pilot_ids.json') else random.Random(169).sample(
        sorted(k for k, v in P.items() if any(c.startswith('math') for c in v['cats'])), 40)
    os.makedirs('txt', exist_ok=True)
    pat = re.compile(r'(GRH|ERH|Generali[sz]ed Riemann|Extended Riemann|Riemann [Hh]ypothesis|\bRH\b|Artin.{0,20}conjecture|Lindel)', re.I)
    out = {}
    for k in ids:
        t = f"txt/{k.replace('/', '_')}.txt"
        if not os.path.exists(t):
            req = urllib.request.Request(f"https://arxiv.org/pdf/{P[k]['id']}", headers={'User-Agent': 'grh-map-research/0.1'})
            open('tmp.pdf', 'wb').write(urllib.request.urlopen(req, timeout=90).read())
            subprocess.run(['pdftotext', '-q', 'tmp.pdf', t]); time.sleep(3)
        flat = ' '.join(re.sub(r'-\n(\w)', r'\1', open(t, errors='ignore').read()).split())
        spans = []
        for m in pat.finditer(flat):
            a, b = max(0, m.start() - 350), min(len(flat), m.end() + 350)
            if spans and a <= spans[-1][1]:
                spans[-1][1] = b
            else:
                spans.append([a, b])
        out[k] = {'id': P[k]['id'], 'title': P[k]['title'], 'abstract': P[k]['abstract'], 'snippets': [flat[a:b] for a, b in spans][:25]}
    json.dump(out, open('pilot_snippets.json', 'w'), indent=1)
    for b in range(4):
        json.dump({k: out[k] for k in ids[b * 10:(b + 1) * 10]}, open(f'batch{b}.json', 'w'), indent=1)
