import json, os, re, subprocess, time, urllib.request
P = json.load(open('corpus.json')); ids = json.load(open('full_ids.json'))
os.makedirs('txt', exist_ok=True)
pat = re.compile(r'(GRH|ERH|Generali[sz]ed Riemann|Extended Riemann|Riemann [Hh]ypothesis|\bRH\b|Artin.{0,20}conjecture|Lindel)', re.I)
out, fail = {}, []
for n, k in enumerate(ids):
    t = f"txt/{k.replace('/', '_')}.txt"
    if not os.path.exists(t):
        try:
            req = urllib.request.Request(f"https://arxiv.org/pdf/{P[k]['id']}", headers={'User-Agent': 'grh-map-research/0.1'})
            open('tmp.pdf', 'wb').write(urllib.request.urlopen(req, timeout=90).read())
            subprocess.run(['pdftotext', '-q', 'tmp.pdf', t], timeout=120)
        except Exception as e:
            fail.append((k, str(e))); continue
        finally:
            time.sleep(3)
    flat = ' '.join(re.sub(r'-\n(\w)', r'\1', open(t, errors='ignore').read()).split())
    spans = []
    for m in pat.finditer(flat):
        a, b = max(0, m.start() - 350), min(len(flat), m.end() + 350)
        if spans and a <= spans[-1][1]: spans[-1][1] = b
        else: spans.append([a, b])
    out[k] = {'id': P[k]['id'], 'title': P[k]['title'], 'abstract': P[k]['abstract'], 'snippets': [flat[a:b] for a, b in spans][:25]}
    if n % 20 == 0: print(n, flush=True)
ks = list(out)
for b in range(0, len(ks), 15):
    json.dump({k: out[k] for k in ks[b:b+15]}, open(f'fbatch{b//15}.json', 'w'), indent=1)
print('done', len(out), 'failed', fail)
